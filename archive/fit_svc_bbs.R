# Decomposed SVC SDM for BBS, fit with lme4/blme (Figure 1d of the manuscript).
#
# Implements the "decomposed spatially varying coefficient SDM" proposed in the
# Discussion: each environmental variable's spatial and temporal components get a
# single (fixed) coefficient, while its residual (local spatio-temporal) component
# gets a population-specific coefficient -- a per-stratum random slope. Because a
# per-species model with 8 random slopes is singular under plain lmer (the slope
# variances collapse to 0), the SVC is fit with blme (a weak prior on the
# random-effects covariance keeps the population slopes estimable).
#
# Forecast evaluation mirrors fit_rf_bbs.R: train < 2011, test 2011-2020,
# stratum-level. Compares species-wide (across-stratum means) and population-level
# (within-stratum year-to-year, median across strata) correlations against the RF
# results in Table 1 (decomposed BBS: species-wide 0.85, population-level 0.08).

library(tidyverse)
library(lme4)
library(blme)

bbs <- readRDS("data/data_bbs_nozero.rds")

# 8 modelled bioclim variables (as in fit_rf_bbs.R).
vars <- c("bio2", "bio3", "bio5", "bio8", "bio9", "bio15", "bio16", "bio18")
comp <- as.vector(t(outer(vars, c("spatial", "temporal", "residual"), paste, sep = "_")))
min_test_years <- 5 # strata need >= this many test years for a within-stratum correlation


# Filtering (mirror fit_rf_bbs.R) -----------------------------------------

train <- filter(bbs, year < 2011)
test <- filter(bbs, year >= 2011 & year < 2021)

yr_n <- train %>%
  group_by(species_id, site_id) %>%
  summarise(n = sum(abundance > 0), .groups = "drop") %>%
  filter(n > 4)
train$ss <- paste(train$species_id, train$site_id)
train <- filter(train, ss %in% paste(yr_n$species_id, yr_n$site_id))
site_n <- train %>%
  group_by(species_id) %>%
  summarise(n = n_distinct(site_id), .groups = "drop") %>%
  filter(n > 4)
train <- filter(train, species_id %in% site_n$species_id)
species <- unique(train$species_id)


# Stratum-level aggregation -----------------------------------------------

strata_agg <- function(df, sp) {
  filter(df, species_id == sp) %>%
    group_by(strata, year) %>%
    summarise(across(all_of(c("abundance", comp, "elevs", "lat", "long", "party_hours")), mean),
      .groups = "drop"
    )
}


# Model formulas ----------------------------------------------------------

controls <- c("elevs", "lat", "long", "party_hours")
# decomposed SDM: all three components fixed, stratum random intercept
f_dec <- as.formula(paste(
  "log(abundance) ~", paste(c(comp, controls), collapse = " + "), "+ (1 | strata)"
))
# decomposed SVC SDM: spatial + temporal fixed, residual = per-stratum random slope
fixed_svc <- paste(c(paste0(vars, "_spatial"), paste0(vars, "_temporal"), controls), collapse = " + ")
re_svc <- paste(c("(1 | strata)", sprintf("(0 + %s_residual | strata)", vars)), collapse = " + ")
f_svc <- as.formula(paste("log(abundance) ~", fixed_svc, "+", re_svc))

ctrl <- lmerControl(
  optimizer = "bobyqa", calc.derivs = FALSE,
  check.conv.singular = "ignore", check.conv.grad = "ignore"
)

evalfit <- function(fit, te) {
  te$pred <- predict(fit, newdata = te, allow.new.levels = TRUE)
  te$obs <- log(te$abundance)
  sw <- te %>%
    group_by(strata) %>%
    summarise(o = mean(obs), p = mean(pred), .groups = "drop")
  pl <- te %>%
    group_by(strata) %>%
    filter(n() >= min_test_years) %>%
    summarise(r = cor(obs, pred), .groups = "drop")
  c(sw = suppressWarnings(cor(sw$o, sw$p)), pl = median(pl$r, na.rm = TRUE))
}


# Fit both models per species ---------------------------------------------

pb <- txtProgressBar(max = length(species), style = 3)
res <- vector("list", length(species))
for (i in seq_along(species)) {
  sp <- species[i]
  tr <- strata_agg(train, sp)
  te <- strata_agg(test, sp)
  setTxtProgressBar(pb, i)
  if (n_distinct(tr$strata) < 5 || nrow(te) < min_test_years) next

  out <- tryCatch(
    {
      m_dec <- suppressWarnings(lmer(f_dec, data = tr, control = ctrl))
      m_svc <- suppressWarnings(blmer(f_svc, data = tr, control = ctrl,
        cov.prior = gamma(shape = 2.5, rate = 0)))
      r_dec <- evalfit(m_dec, te)
      r_svc <- evalfit(m_svc, te)
      tibble(
        species_id = sp, n_strata = n_distinct(tr$strata),
        dec_sw = r_dec["sw"], dec_pl = r_dec["pl"],
        svc_sw = r_svc["sw"], svc_pl = r_svc["pl"],
        svc_singular = isSingular(m_svc)
      )
    },
    error = function(e) NULL
  )
  res[[i]] <- out
}
close(pb)

res <- bind_rows(res)
saveRDS(res, "data/svc_bbs_results.rds")


# Summary vs RF Table 1 ---------------------------------------------------

qsum <- function(x) sprintf("%.2f (%.2f - %.2f)", median(x, na.rm = TRUE),
  quantile(x, 0.05, na.rm = TRUE), quantile(x, 0.95, na.rm = TRUE))

cat("\n\n=== BBS forecast performance: decomposed SVC SDM (blme) vs RF Table 1 ===\n")
cat("species fit:", nrow(res), "\n\n")
cat(sprintf("%-28s %-22s %-22s\n", "Model", "Species-wide", "Population-level"))
cat(sprintf("%-28s %-22s %-22s\n", "RF decomposed (Table 1)", "0.85 (0.58 - 0.95)", "0.08 (-0.13 - 0.32)"))
cat(sprintf("%-28s %-22s %-22s\n", "lmer decomposed", qsum(res$dec_sw), qsum(res$dec_pl)))
cat(sprintf("%-28s %-22s %-22s\n", "blme decomposed SVC", qsum(res$svc_sw), qsum(res$svc_pl)))
cat("\nSVC non-singular fits:", sum(!res$svc_singular, na.rm = TRUE), "/", nrow(res), "\n")
cat("species where SVC pop-level > decomposed pop-level:",
  sum(res$svc_pl > res$dec_pl, na.rm = TRUE), "/", nrow(res), "\n")
