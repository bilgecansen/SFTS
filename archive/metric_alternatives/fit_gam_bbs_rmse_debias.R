# RMSE skill with an ADDITIVE per-population LEVEL bias correction (Waldock et al.
# 2022 bias: SDMs over-predict low / under-predict high, shrinking each
# population's predicted LEVEL toward the species mean). Flip is null/model
# (>1 => model beats the per-population climatology null).
#
# Decomposition (within population, test years):
#   MSE_model = [Var_obs + Var_pred - 2Cov] + (ybar - pbar)^2   <- level bias term
#   MSE_null  =  Var_obs                    + (ybar - m)^2
# The SDM pays the level-bias term (ybar - pbar)^2; the null does not. We remove
# it with a LEAKAGE-FREE additive shift estimated on TRAINING only:
#   bias_pop = mean(train predictions for pop) - m_pop      (m_pop = training mean)
#   p_corrected = p_test - bias_pop
# i.e. give each model the per-population intercept it lacked. No test
# observations are used. We report raw vs level-corrected flipped ratios.
#
# Same four MAIN models / data / filters / split as scripts/fit_gam_bbs.R.

library(tidyverse)
library(mgcv)
library(foreach)

LIMIT <- as.numeric(Sys.getenv("LIMIT", "Inf"))
min_test_years <- 5

vars <- c("bio2", "bio3", "bio5", "bio8", "bio9", "bio15", "bio16", "bio18")
raw_terms <- vars
comp_terms <- as.vector(t(outer(vars, c("spatial", "temporal", "residual"), paste, sep = "_")))
svc_terms <- paste0(vars, "_residual")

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

# flipped per-population RMSE skill: median over pops of RMSE_null / RMSE_model
ratio_flip <- function(strata, y, pred, tm) {
  tibble(strata, y, pred, tm) %>% group_by(strata) %>%
    summarise(rm = sqrt(mean((y - pred)^2)), r0 = sqrt(mean((y - tm)^2)), .groups = "drop") %>%
    mutate(ratio = if_else(rm > 0, r0 / rm, NA_real_)) %>% pull(ratio) %>% median(na.rm = TRUE)
}

n_run <- min(LIMIT, length(species))
cat(sprintf("GAM BBS RMSE debias: %d species, raw vs level-corrected, null/model\n", n_run)); flush.console()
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

  # per-population training mean (null + anchor)
  mtab <- tr %>% group_by(strata) %>% summarise(m = mean(log(abundance)), .groups = "drop")
  te <- left_join(te, mtab, by = "strata")
  te_static <- te; te_static[paste0(vars, "_spatial")] <- te[vars]
  y <- log(te$abundance); st <- te$strata; tm <- te$m
  # per-population TEST mean (for the fair same-anchor null)
  ytm <- tibble(idx = seq_along(st), strata = st, y = y) %>%
    group_by(strata) %>% mutate(mm = mean(y)) %>% ungroup() %>% arrange(idx) %>% pull(mm)

  # returns c(raw, cor, oracle) flipped ratio for one model
  eval_model <- function(f, tr_data, te_data) {
    mfit <- bam(f, data = tr, discrete = TRUE, method = "fREML")
    p_tr <- as.numeric(predict(mfit, tr_data))       # training predictions (for bias)
    p_te <- as.numeric(predict(mfit, te_data))
    btab <- tibble(strata = tr$strata, p = p_tr) %>% group_by(strata) %>%
      summarise(mp = mean(p), .groups = "drop") %>% left_join(mtab, by = "strata") %>%
      mutate(bias = mp - m)                          # training-estimated level bias
    bvec <- tibble(strata = st) %>% left_join(select(btab, strata, bias), by = "strata") %>% pull(bias)
    # ORACLE: shift each pop so its test-prediction mean == its test-observation mean
    p_or <- tibble(idx = seq_along(st), strata = st, y = y, p = p_te) %>%
      group_by(strata) %>% mutate(p_or = p - mean(p) + mean(y)) %>%
      ungroup() %>% arrange(idx) %>% pull(p_or)
    c(raw = ratio_flip(st, y, p_te, tm),
      cor = ratio_flip(st, y, p_te - bvec, tm),
      oracle = ratio_flip(st, y, p_or, tm),      # model@test-level vs null@train-mean
      fair = ratio_flip(st, y, p_or, ytm))       # both@test-level: pure fluctuation skill
  }

  tryCatch({
    s <- eval_model(f_static,  tr,        te_static)  # static trained on tr (spatial=climatology)
    d <- eval_model(f_dynamic, tr,        te)
    c <- eval_model(f_decomp,  tr,        te)
    v <- eval_model(f_svc,     tr,        te)
    tibble(species_id = sp, n_strata = n_distinct(tr$strata),
      static_raw = s["raw"],  static_cor = s["cor"],  static_or = s["oracle"],  static_fair = s["fair"],
      dynamic_raw = d["raw"], dynamic_cor = d["cor"], dynamic_or = d["oracle"], dynamic_fair = d["fair"],
      decomp_raw = c["raw"],  decomp_cor = c["cor"],  decomp_or = c["oracle"],  decomp_fair = c["fair"],
      svc_raw = v["raw"],     svc_cor = v["cor"],     svc_or = v["oracle"],     svc_fair = v["fair"])
  }, error = function(e) NULL)
}
res <- bind_rows(res)
saveRDS(res, "data/gam_bbs_rmse_debias_results.rds")

q <- function(x) sprintf("%.3f [%.3f-%.3f]", median(x, na.rm = TRUE),
  quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
cat(sprintf("\n\n=== population-level RMSE skill, %d species  (null/model, >1 beats climatology) ===\n", nrow(res)))
cat("RAW      : no correction\n")
cat("CORRECTED: training-estimated level bias removed (leakage-free, both anchored to training mean) -- the FAIR operational number\n")
cat("ORACLE   : model anchored to its TEST mean vs null@training-mean (uses test info; inflated by level drift)\n")
cat("FAIR-ORAC: model AND null both anchored to TEST mean (pure fluctuation skill: >1 iff 2Cov>Var_pred)\n\n")
cat(sprintf("%-9s %-17s %-4s  %-17s %-4s  %-17s %-4s  %-17s %-4s\n", "model",
  "RAW", "%>1", "CORRECTED", "%>1", "ORACLE", "%>1", "FAIR-ORAC", "%>1"))
for (m in c("static", "dynamic", "decomp", "svc")) {
  rr <- res[[paste0(m, "_raw")]]; cc <- res[[paste0(m, "_cor")]]
  oo <- res[[paste0(m, "_or")]]; ff <- res[[paste0(m, "_fair")]]
  cat(sprintf("%-9s %-17s %-4.2f  %-17s %-4.2f  %-17s %-4.2f  %-17s %-4.2f\n",
    m, q(rr), mean(rr > 1, na.rm = TRUE), q(cc), mean(cc > 1, na.rm = TRUE),
    q(oo), mean(oo > 1, na.rm = TRUE), q(ff), mean(ff > 1, na.rm = TRUE)))
}
cat("\nsaved -> data/gam_bbs_rmse_debias_results.rds\n")
