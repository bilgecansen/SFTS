# ALTERNATIVE METRIC (not a new model): population-level RMSE skill score.
# Same four MAIN models, same data/filters/split as scripts/fit_gam_bbs.R
# (train < 2011, test 2011-2020, no buffer). For every model we compute, WITHIN
# each population (strata):
#   RMSE_model = sqrt(mean( (y - yhat)^2 ))                over the test years
#   RMSE_null  = sqrt(mean( (y - trainmean_s)^2 ))         flat line at that
#                population's TRAINING mean log-abundance
#   ratio_s    = RMSE_model / RMSE_null      (<1 => model beats climatology)
# Everything is in log space, matching the correlation metric.
#
# Per species we report two aggregations of the per-population ratio:
#   ratio_med : median of ratio_s across the species' populations (mirrors the
#               population-level correlation, each population weighted equally)
#   pooled    : sqrt( sum_s SSE_model / sum_s SSE_null )  (point-weighted skill)
# The population-level null (per-population mean) removes the spatial/level
# signal, so any ratio < 1 is genuine within-population forecasting skill.

library(tidyverse)
library(mgcv)
library(foreach)

LIMIT <- as.numeric(Sys.getenv("LIMIT", "Inf"))

vars <- c("bio2", "bio3", "bio5", "bio8", "bio9", "bio15", "bio16", "bio18")
raw_terms <- vars
comp_terms <- as.vector(t(outer(vars, c("spatial", "temporal", "residual"), paste, sep = "_")))
svc_terms <- paste0(vars, "_residual")
min_test_years <- 5

bbs <- readRDS("data/data_bbs_nozero.rds")
bbs_train <- filter(bbs, year < 2011)
bbs_test  <- filter(bbs, year >= 2011 & year < 2021)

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
agg <- function(df, sp) filter(df, species_id == sp) %>%
  group_by(strata, year) %>% summarise(across(all_of(keep), mean), .groups = "drop")

sm <- function(x) paste(sprintf("s(%s)", x), collapse = " + ")
ctrl <- "elevs + party_hours"
f_static  <- as.formula(paste("log(abundance) ~", sm(paste0(vars, "_spatial")), "+", ctrl))
f_dynamic <- as.formula(paste("log(abundance) ~", sm(raw_terms), "+", ctrl))
f_decomp  <- as.formula(paste("log(abundance) ~", sm(comp_terms), "+", ctrl))
f_svc <- as.formula(paste("log(abundance) ~",
  sm(c(paste0(vars, "_spatial"), paste0(vars, "_temporal"))), "+", ctrl,
  "+ s(strata, bs='re') +", paste(sprintf("s(strata, %s, bs='re')", svc_terms), collapse = " + ")))

# per-population RMSE skill: returns c(ratio_med, pooled)
rmse_skill <- function(strata, y, pred, tm) {
  d <- tibble(strata, y, pred, tm) %>% group_by(strata) %>%
    summarise(sse_m = sum((y - pred)^2), sse_0 = sum((y - tm)^2),
      rm = sqrt(mean((y - pred)^2)), r0 = sqrt(mean((y - tm)^2)), .groups = "drop") %>%
    mutate(ratio = if_else(r0 > 0, rm / r0, NA_real_))
  c(ratio_med = median(d$ratio, na.rm = TRUE),
    pooled = sqrt(sum(d$sse_m) / sum(d$sse_0)))
}

n_run <- min(LIMIT, length(species))
cat(sprintf("GAM BBS RMSE-skill: %d species (of %d)\n", n_run, length(species))); flush.console()
t0 <- Sys.time()

res <- foreach(i = 1:n_run) %do% {
  sp <- species[i]
  tr <- agg(bbs_train3, sp) %>% mutate(strata = factor(strata))
  te <- agg(bbs_test, sp)
  te <- te %>%
    filter(strata %in% levels(tr$strata)) %>%
    group_by(strata) %>% filter(n() >= min_test_years) %>% ungroup() %>%
    mutate(strata = factor(strata, levels = levels(tr$strata)))

  if (i %% 25 == 0 || i == n_run) {
    cat(sprintf("  %d/%d (%.0fs)\n", i, n_run,
      as.numeric(difftime(Sys.time(), t0, units = "secs")))); flush.console()
  }
  if (n_distinct(tr$strata) < 5 || nrow(te) < min_test_years) return(NULL)

  # per-population training-mean of the response (log abundance) = the null
  tmean <- tr %>% group_by(strata) %>% summarise(tm = mean(log(abundance)), .groups = "drop")
  te <- left_join(te, tmean, by = "strata")

  te_static <- te
  te_static[paste0(vars, "_spatial")] <- te[vars]
  y <- log(te$abundance); st <- te$strata; tm <- te$tm
  fit <- function(f, newd) as.numeric(predict(bam(f, data = tr, discrete = TRUE, method = "fREML"), newd))

  tryCatch({
    a <- rmse_skill(st, y, fit(f_static, te_static), tm)
    b <- rmse_skill(st, y, fit(f_dynamic, te), tm)
    c <- rmse_skill(st, y, fit(f_decomp, te), tm)
    d <- rmse_skill(st, y, fit(f_svc, te), tm)
    tibble(species_id = sp, n_strata = n_distinct(tr$strata),
      static_rm = a["ratio_med"], static_pool = a["pooled"],
      dynamic_rm = b["ratio_med"], dynamic_pool = b["pooled"],
      decomp_rm = c["ratio_med"], decomp_pool = c["pooled"],
      svc_rm = d["ratio_med"], svc_pool = d["pooled"])
  }, error = function(e) NULL)
}
res <- bind_rows(res)
saveRDS(res, "data/gam_bbs_rmse_results.rds")

# Summary -----------------------------------------------------------------
q <- function(x) sprintf("%.3f [%.3f-%.3f]", median(x, na.rm = TRUE),
  quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
cat(sprintf("\n\n=== population-level RMSE skill, %d species (ratio = RMSE_model / RMSE_null) ===\n", nrow(res)))
cat("null = each population's TRAINING-mean log-abundance (flat line). <1 => beats climatology.\n\n")
cat(sprintf("%-12s %-26s %-8s %-26s %-8s\n",
  "model", "median-of-pop ratio [IQR]", "%<1", "pooled ratio [IQR]", "%<1"))
for (m in c("static", "dynamic", "decomp", "svc")) {
  rm <- res[[paste0(m, "_rm")]]; pl <- res[[paste0(m, "_pool")]]
  cat(sprintf("%-12s %-26s %-8.2f %-26s %-8.2f\n",
    m, q(rm), mean(rm < 1, na.rm = TRUE), q(pl), mean(pl < 1, na.rm = TRUE)))
}
cat("\nsaved -> data/gam_bbs_rmse_results.rds\n")
