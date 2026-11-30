# TREND metric: per-population decadal trend across the test years, from
# observations vs from each model's predictions, then species-wide correlation
# of those trends across populations. Tests whether the model gets the DIRECTION
# and magnitude of each population's change right (rising vs falling populations),
# as opposed to its mean level (species-wide) or year-to-year wiggle (pop-level).
#
# Per population (strata) in the test set (2011-2020, >=5 test years):
#   b_obs  = slope of log(observed abundance) ~ year
#   b_pred = slope of model-predicted log-abundance ~ year
# Per species per model:
#   trend_cor = cor(b_obs, b_pred) across that species' populations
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

slope <- function(x, z) { xc <- x - mean(x); s <- sum(xc^2); if (s == 0) NA_real_ else sum(xc * (z - mean(z))) / s }
# species-wide correlation of per-population trends (b_obs vs b_pred across pops)
trend_cor <- function(strata, year, y, pred) {
  d <- tibble(strata, year, y, pred) %>% group_by(strata) %>%
    summarise(b_obs = slope(year, y), b_pred = slope(year, pred), .groups = "drop")
  suppressWarnings(cor(d$b_obs, d$b_pred, use = "complete.obs"))
}

n_run <- min(LIMIT, length(species))
cat(sprintf("GAM BBS TREND: %d species, per-pop test trend, species-wide cor of trends\n", n_run)); flush.console()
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

  te_static <- te; te_static[paste0(vars, "_spatial")] <- te[vars]
  yr <- te$year; y <- log(te$abundance); st <- te$strata
  fit <- function(f, newd) as.numeric(predict(bam(f, data = tr, discrete = TRUE, method = "fREML"), newd))

  tryCatch({
    ps <- fit(f_static, te_static); pd <- fit(f_dynamic, te)
    pc <- fit(f_decomp, te); pv <- fit(f_svc, te)
    tibble(species_id = sp, n_strata = n_distinct(te$strata),
      static_tr = trend_cor(st, yr, y, ps), dynamic_tr = trend_cor(st, yr, y, pd),
      decomp_tr = trend_cor(st, yr, y, pc), svc_tr = trend_cor(st, yr, y, pv))
  }, error = function(e) NULL)
}
res <- bind_rows(res)
saveRDS(res, "data/gam_bbs_trend_results.rds")

q <- function(x) sprintf("%.3f [%.3f-%.3f]  (5-95%%: %.2f, %.2f)", median(x, na.rm = TRUE),
  quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE),
  quantile(x, .05, na.rm = TRUE), quantile(x, .95, na.rm = TRUE))
cat(sprintf("\n\n=== species-wide correlation of per-population TEST trends, %d species ===\n", nrow(res)))
cat("b_obs vs b_pred across populations (does the model get which populations rise/fall right?)\n\n")
cat(sprintf("%-12s %-40s %s\n", "model", "trend correlation [IQR]", "%>0"))
for (m in c("static", "dynamic", "decomp", "svc")) {
  x <- res[[paste0(m, "_tr")]]
  cat(sprintf("%-12s %-40s %.2f\n", m, q(x), mean(x > 0, na.rm = TRUE)))
}
cat("\nsaved -> data/gam_bbs_trend_results.rds\n")
