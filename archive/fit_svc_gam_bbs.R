# Decomposed SVC SDM for BBS, fit with mgcv GAMs -- a faster, more canonical
# alternative to the blme version (scripts/fit_svc_bbs.R).
#
# mgcv fits the spatially varying residual coefficient two ways:
#   re : s(strata, var_residual, bs="re")     -- independent per-population slope,
#        penalized (the blme analog, but REML-penalized so never singular)
#   sp : s(long, lat, by = var_residual)      -- coefficient varies smoothly over
#        space (the canonical SVC of Thorson 2023 / Doser 2024 that the paper cites)
#
# Spatial + temporal (+ lag_temporal) components enter as nonlinear smooths s();
# per-stratum random intercept via s(strata, bs="re"). Forecast evaluation mirrors fit_rf_bbs.R
# (train < 2011, test 2011-2020) and reports TRAIN vs TEST population-level to show
# the fit-but-don't-forecast (temporal non-stationarity) pattern.

library(tidyverse)
library(mgcv)

bbs <- readRDS("data/data_bbs_nozero.rds")
vars <- c("bio2", "bio3", "bio5", "bio8", "bio9", "bio15", "bio16", "bio18")
# each variable + its one-year lag; lag_spatial dropped (redundant with spatial),
# matching the RF decomposed predictor set. residual + lag_residual get the SVC.
comp <- as.vector(t(outer(vars,
  c("spatial", "temporal", "residual", "lag_temporal", "lag_residual"), paste, sep = "_")))
svc_terms <- c(paste0(vars, "_residual"), paste0(vars, "_lag_residual"))
min_test_years <- 5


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

strata_agg <- function(df, sp) {
  filter(df, species_id == sp) %>%
    group_by(strata, year) %>%
    summarise(across(all_of(c("abundance", comp, "elevs", "lat", "long", "party_hours")), mean),
      .groups = "drop"
    ) %>%
    mutate(strata = factor(strata))
}


# Formulas ----------------------------------------------------------------

# spatial + temporal + lag_temporal components are nonlinear smooths; residual +
# lag_residual are the spatially varying coefficients. elevs/party_hours stay
# linear. lat/long are not used as linear terms (only inside the f_sp spatial smooth).
sm <- paste(sprintf("s(%s)", c(paste0(vars, "_spatial"), paste0(vars, "_temporal"),
  paste0(vars, "_lag_temporal"))), collapse = " + ")
lin <- paste(c(sm, "elevs", "party_hours"), collapse = " + ")
f_re <- as.formula(paste(
  "log(abundance) ~", lin, "+ s(strata, bs='re') +",
  paste(sprintf("s(strata, %s, bs='re')", svc_terms), collapse = " + ")
))
f_sp <- as.formula(paste(
  "log(abundance) ~", lin, "+ s(strata, bs='re') +",
  paste(sprintf("s(long, lat, by=%s, k=12)", svc_terms), collapse = " + ")
))

plcor <- function(d) {
  d %>%
    group_by(strata) %>%
    filter(n() >= min_test_years) %>%
    summarise(r = cor(log(abundance), pred), .groups = "drop") %>%
    pull(r) %>%
    median(na.rm = TRUE)
}
swcor <- function(d) {
  s <- d %>%
    group_by(strata) %>%
    summarise(o = mean(log(abundance)), p = mean(pred), .groups = "drop")
  suppressWarnings(cor(s$o, s$p))
}


# Fit both SVC variants per species ---------------------------------------

pb <- txtProgressBar(max = length(species), style = 3)
res <- vector("list", length(species))
for (i in seq_along(species)) {
  sp <- species[i]
  tr <- strata_agg(train, sp)
  te <- strata_agg(test, sp)
  te <- filter(te, strata %in% levels(tr$strata)) # forecast only trained populations
  setTxtProgressBar(pb, i)
  if (n_distinct(tr$strata) < 5 || nrow(te) < min_test_years) next

  out <- tryCatch(
    {
      m_re <- bam(f_re, data = tr, discrete = TRUE, method = "fREML")
      m_sp <- bam(f_sp, data = tr, discrete = TRUE, method = "fREML")
      pack <- function(m) {
        tr$pred <- as.numeric(predict(m, tr))
        te$pred <- as.numeric(predict(m, te))
        c(tr_pl = plcor(tr), te_sw = swcor(te), te_pl = plcor(te))
      }
      a <- pack(m_re)
      b <- pack(m_sp)
      tibble(
        species_id = sp, n_strata = n_distinct(tr$strata),
        re_tr_pl = a["tr_pl"], re_sw = a["te_sw"], re_pl = a["te_pl"],
        sp_tr_pl = b["tr_pl"], sp_sw = b["te_sw"], sp_pl = b["te_pl"]
      )
    },
    error = function(e) NULL
  )
  res[[i]] <- out
}
close(pb)
res <- bind_rows(res)
saveRDS(res, "data/svc_gam_bbs_results.rds")


# Summary -----------------------------------------------------------------

q <- function(x) sprintf("%.2f (%.2f - %.2f)", median(x, na.rm = TRUE),
  quantile(x, 0.05, na.rm = TRUE), quantile(x, 0.95, na.rm = TRUE))

cat("\n\n=== BBS decomposed SVC SDM: mgcv GAM variants (", nrow(res), "species) ===\n")
cat(sprintf("%-26s %-20s %-20s\n", "Model", "Species-wide (test)", "Pop-level (test)"))
cat(sprintf("%-26s %-20s %-20s\n", "RF decomposed (Table 1)", "0.85 (0.58-0.95)", "0.08 (-0.13-0.32)"))
cat(sprintf("%-26s %-20s %-20s\n", "mgcv SVC (random slope)", q(res$re_sw), q(res$re_pl)))
cat(sprintf("%-26s %-20s %-20s\n", "mgcv SVC (spatial smooth)", q(res$sp_sw), q(res$sp_pl)))
cat("\n--- population-level: TRAIN (in-sample) vs TEST (forecast) ---\n")
cat(sprintf("%-26s TRAIN %-16s TEST %s\n", "mgcv SVC (random slope)", q(res$re_tr_pl), q(res$re_pl)))
cat(sprintf("%-26s TRAIN %-16s TEST %s\n", "mgcv SVC (spatial smooth)", q(res$sp_tr_pl), q(res$sp_pl)))
