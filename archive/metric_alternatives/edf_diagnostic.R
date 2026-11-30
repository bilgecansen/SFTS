# Overfitting / EDF diagnostic for the four MAIN BBS GAM models.
# Fits static, dynamic, decomposed, svc per species on TRAINING data only
# (year < 2011, aggregated to strata-year, same filters as fit_gam_bbs.R) and
# records realized effective degrees of freedom. No test predictions.
#
# Per model per species:
#   n            : aggregated strata-year rows (the GAM sample size)
#   total_edf    : sum(m$edf), the effective number of parameters (penalized)
#   ratio        : total_edf / n  -- overfitting yardstick (want well below ~0.3-0.5)
#   max_sat      : max over SPLINE smooths of edf / (basis dim); ~1 => k is binding
#   n_sat        : # spline smooths with edf/basis > 0.8 (near basis-saturated)
#   re_edf       : total EDF spent on bs='re' terms (svc only; 0 otherwise)
# Compares realized EDF against the scary NOMINAL budgets (219 decomp, ~354 svc).

library(tidyverse)
library(mgcv)
library(foreach)

LIMIT <- as.numeric(Sys.getenv("LIMIT", "Inf"))

vars <- c("bio2", "bio3", "bio5", "bio8", "bio9", "bio15", "bio16", "bio18")
raw_terms <- vars
comp_terms <- as.vector(t(outer(vars, c("spatial", "temporal", "residual"), paste, sep = "_")))
svc_terms <- paste0(vars, "_residual")

bbs <- readRDS("data/data_bbs_nozero.rds")
bbs_train <- filter(bbs, year < 2011)

year_n <- bbs_train %>%
  group_by(species_id, site_id) %>%
  summarise(n = length(abundance[abundance > 0]), .groups = "drop") %>% filter(n > 4)
bbs_train$species_site <- paste(bbs_train$species_id, bbs_train$site_id)
bbs_train2 <- filter(bbs_train, species_site %in% paste(year_n$species_id, year_n$site_id))
site_n <- bbs_train2 %>%
  group_by(species_id) %>% summarize(n = length(unique(site_id)), .groups = "drop") %>% filter(n > 4)
bbs_train3 <- filter(bbs_train2, species_id %in% site_n$species_id)
species <- unique(bbs_train3$species_id)
rm(bbs, bbs_train, bbs_train2)

keep <- c("abundance", "elevs", "party_hours", raw_terms, comp_terms)
agg <- function(sp) filter(bbs_train3, species_id == sp) %>%
  group_by(strata, year) %>% summarise(across(all_of(keep), mean), .groups = "drop")

sm <- function(x) paste(sprintf("s(%s)", x), collapse = " + ")
ctrl <- "elevs + party_hours"
f_static  <- as.formula(paste("log(abundance) ~", sm(paste0(vars, "_spatial")), "+", ctrl))
f_dynamic <- as.formula(paste("log(abundance) ~", sm(raw_terms), "+", ctrl))
f_decomp  <- as.formula(paste("log(abundance) ~", sm(comp_terms), "+", ctrl))
f_svc <- as.formula(paste("log(abundance) ~",
  sm(c(paste0(vars, "_spatial"), paste0(vars, "_temporal"))), "+", ctrl,
  "+ s(strata, bs='re') +", paste(sprintf("s(strata, %s, bs='re')", svc_terms), collapse = " + ")))

# realized EDF stats for one fitted model
edf_stats <- function(m, n) {
  total <- sum(m$edf)
  sp_sat <- map_dbl(m$smooth, function(s) {
    idx <- s$first.para:s$last.para
    if (inherits(s, "random.effect")) return(NA_real_)  # re terms aren't 'saturated'
    sum(m$edf[idx]) / length(idx)                        # edf / basis dim
  })
  re_edf <- sum(map_dbl(m$smooth, function(s) {
    if (!inherits(s, "random.effect")) return(0)
    sum(m$edf[s$first.para:s$last.para])
  }))
  tibble(total_edf = total, ratio = total / n,
    max_sat = max(sp_sat, na.rm = TRUE), n_sat = sum(sp_sat > 0.8, na.rm = TRUE),
    re_edf = re_edf)
}

n_run <- min(LIMIT, length(species))
cat(sprintf("EDF diagnostic: %d species x 4 models\n", n_run)); flush.console()
t0 <- Sys.time()

res <- foreach(i = 1:n_run) %do% {
  sp <- species[i]
  tr <- agg(sp) %>% mutate(strata = factor(strata))
  if (i %% 25 == 0 || i == n_run)
    { cat(sprintf("  %d/%d (%.0fs)\n", i, n_run,
      as.numeric(difftime(Sys.time(), t0, units = "secs")))); flush.console() }
  if (n_distinct(tr$strata) < 5) return(NULL)
  n <- nrow(tr)
  fit <- function(f) tryCatch(bam(f, data = tr, discrete = TRUE, method = "fREML"),
    error = function(e) NULL)
  ms <- list(static = fit(f_static), dynamic = fit(f_dynamic),
    decomp = fit(f_decomp), svc = fit(f_svc))
  if (any(map_lgl(ms, is.null))) return(NULL)
  out <- imap_dfr(ms, ~ mutate(edf_stats(.x, n), model = .y))
  mutate(out, species_id = sp, n = n, n_strata = n_distinct(tr$strata))
}
res <- bind_rows(res)
saveRDS(res, "data/edf_diagnostic.rds")

# Summary ------------------------------------------------------------------
mods <- c("static", "dynamic", "decomp", "svc")
nominal <- c(static = 75, dynamic = 75, decomp = 219, svc = NA)
q <- function(x) sprintf("%.1f [%.1f-%.1f]", median(x, na.rm = TRUE),
  quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))

cat(sprintf("\n\n=== realized EDF across %d species (train only) ===\n", n_distinct(res$species_id)))
cat(sprintf("%-11s %-18s %-20s %-16s %-8s %-8s\n",
  "model", "total_edf", "edf/n ratio", "max spline sat", "n_sat", "share ratio>0.5"))
for (m in mods) {
  d <- filter(res, model == m)
  cat(sprintf("%-11s %-18s %-20s %-16s %-8s %.2f\n",
    m, q(d$total_edf), q(d$ratio), q(d$max_sat),
    q(d$n_sat), mean(d$ratio > 0.5, na.rm = TRUE)))
}
cat("\nnominal (unpenalized) coefs: static 75, dynamic 75, decomp 219, svc ~354 @23 strata\n")
svc <- filter(res, model == "svc")
cat(sprintf("\nsvc breakdown: total_edf %s | random-effect EDF %s | fixed EDF %s\n",
  q(svc$total_edf), q(svc$re_edf), q(svc$total_edf - svc$re_edf)))
cat(sprintf("svc random-effect EDF as share of nominal RE coefs (9*n_strata): median %.2f\n",
  median(svc$re_edf / (9 * svc$n_strata), na.rm = TRUE)))
cat("\nany spline smooth saturated (edf/basis>0.8) -- share of species:\n")
for (m in mods) {
  d <- filter(res, model == m)
  cat(sprintf("  %-11s %.2f\n", m, mean(d$n_sat > 0, na.rm = TRUE)))
}
cat("\nsaved -> data/edf_diagnostic.rds\n")
