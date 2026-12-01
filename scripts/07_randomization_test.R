# 07  Randomization test of every fig2 cell
#
# fig2 reports, for each response (family, class and total biomass, alpha richness) and each part
# of the decomposition (abundance distribution; global, DBO 1, DBO 2 and DBO 3 trajectories;
# station trajectory), the skill of the best of the five models. This tests each of those 24
# values against models trained on randomized data.
#
# RANDOMIZATION. The training response is shuffled among the training rows, within each taxon,
# which breaks the link between environment and response while keeping each taxon's values. The
# cell's winning model is refitted on the shuffled data, with the same settings as the main fit,
# and predicts the same test rows. The gates (which taxa, which test stations) come from the real
# data and are held fixed, so the observed and randomized skills score the same test set.
#
# p VALUE. One-sided: the share of shuffles whose skill reaches the observed skill,
# p = #{randomized skill >= observed} / N, with N = 1000. p = 0 means no shuffle reached it.
#
# The observed skills and the winning models are computed from the saved predictions exactly as
# 08_plot_figures.R computes fig2, and the script checks that refitting each winner on the
# unshuffled data reproduces its saved predictions.
#
# Input   data/{family_biomass,class_biomass,total_biomass,alpha_richness}_preds.rds (02-05)
#         the response CSVs, data/decomp_dbo_traintest.rds and data/dbo_env.csv, via functions.R
# Output  data/randomization_test.rds   one row per fig2 cell: response, part, best model,
#                                       observed skill, mean randomized skill, p
#
# Runs on every core (separate R processes; forked workers crash in the numeric libraries on
# macOS). 1000 shuffles take about 37 minutes on 12 cores.

suppressMessages({ library(tidyverse); library(ranger); library(mgcv); library(parallel) })
source("scripts/functions.R")

N_SHUFFLE <- 1000
CORES <- detectCores()

E <- setup_env(); TM <- E$TM
RESP <- list(
  family   = list(d = rd("dbo_family.csv") %>% rename(taxon = family), col = "biomass", resp = fourth),
  class    = list(d = rd("dbo_class.csv") %>% filter(class != "Total") %>% rename(taxon = class),
                  col = "biomass", resp = fourth),
  total    = list(d = rd("dbo_class.csv") %>% filter(class == "Total") %>% rename(taxon = class),
                  col = "biomass", resp = fourth),
  richness = list(d = rd("dbo_richness.csv") %>% mutate(taxon = "Richness"), col = "richness",
                  resp = identity))
TT <- map(RESP, ~ prep_response(.x$d, .x$col, .x$resp, E))

# ---- one model's test-block predictions, as in fit_response() ----------------------------------
predict_one <- function(mod, tr, te, threads = 0) {
  p <- if (startsWith(mod, "rf_")) {
    terms <- switch(mod, rf_static = TM$rf_static, rf_dynamic = TM$rf_dynamic, rf_svc = TM$svc)
    out <- numeric(nrow(te))
    for (tx in levels(tr$taxon)) {
      i <- which(te$taxon == tx)
      nd <- te[i, ]; if (mod == "rf_static") nd <- as_static(nd, TM)
      m <- ranger(as.formula(paste("resp ~", paste(terms, collapse = " + "))),
                  data = filter(tr, taxon == tx), num.trees = NTREE, seed = 1, num.threads = threads)
      out[i] <- as.numeric(predict(m, data = as.data.frame(nd))$predictions)
    }
    out
  } else switch(mod,
    gam_static  = gam_fit(TM$static,  tr, as_static(te, TM)),
    gam_dynamic = gam_fit(TM$dynamic, tr, te, spatial = TRUE))
  tibble(taxon = as.character(te$taxon), DBOreg = te$DBOreg, stn = te$StationNme,
         year = te$DataYear, y = te$resp, p = p)
}

# ---- fig2's cells: skill per part, pooled over taxa that pass the residual-df filter ------------
PARTS <- c("ab", "tr_global", "tr_1", "tr_2", "tr_3", "st")
cell_skill <- function(x) {
  x <- mutate(x, ry = paste(DBOreg, year))
  r <- x %>% group_split(taxon) %>% map_dfr(function(t) {
    if (nrow(t) - (n_distinct(t$stn) + n_distinct(t$ry)) < MIN_RESID_DF) return(NULL)
    g <- function(v) {
      f1 <- fitted(lm(v ~ factor(t$stn))); f2 <- fitted(lm(v ~ factor(t$stn) + factor(t$year)))
      f3 <- fitted(lm(v ~ factor(t$stn) + factor(t$year) + factor(t$ry)))
      by_reg <- function(z) as.numeric(tapply(z, t$DBOreg, sum)[c("1", "2", "3")])
      c(sum((f1 - mean(v))^2), sum((f2 - f1)^2), by_reg((f3 - f2)^2), sum((v - f3)^2))
    }
    tibble(part = PARTS, e = g(t$y - t$p), o = g(t$y)) %>% replace_na(list(e = 0, o = 0))
  })
  r %>% group_by(part) %>% summarise(skill = 1 - sum(e) / sum(o), .groups = "drop")
}

# ---- observed skill and the winning model of each cell -----------------------------------------
saved <- map_dfr(c("family_biomass", "class_biomass", "total_biomass", "alpha_richness"),
                 ~ readRDS(sprintf("data/%s_preds.rds", .x))) %>% filter(holdout == "Train/test")
obs <- saved %>% group_split(rung, model) %>%
  map_dfr(~ cell_skill(.x) %>% mutate(rung = .x$rung[1], model = .x$model[1]))
best <- obs %>% group_by(rung, part) %>% slice_max(skill, n = 1, with_ties = FALSE) %>% ungroup()
NEED <- distinct(best, rung, model)
stopifnot(nrow(best) == 24)

for (k in seq_len(nrow(NEED))) {
  rg <- NEED$rung[k]; mod <- NEED$model[k]
  f <- predict_one(mod, TT[[rg]]$tr, TT[[rg]]$te)
  m <- inner_join(f, filter(saved, rung == rg, model == mod), by = c("taxon", "stn", "year"))
  stopifnot(nrow(m) == nrow(f), max(abs(m$p.x - m$p.y)) < 1e-8)
}
cat(sprintf("%d cells, %d response x model refits checked against the saved predictions\n",
            nrow(best), nrow(NEED)))

# ---- randomized skills ---------------------------------------------------------------------------
one_shuffle <- function(i) {
  set.seed(10000 + i)
  map_dfr(seq_len(nrow(NEED)), function(k) {
    rg <- NEED$rung[k]; mod <- NEED$model[k]
    tr <- TT[[rg]]$tr %>% group_by(taxon) %>% mutate(resp = sample(resp)) %>% ungroup()
    cell_skill(predict_one(mod, tr, TT[[rg]]$te, threads = 1)) %>%
      mutate(rung = rg, model = mod, shuffle = i)
  })
}

t0 <- Sys.time()
cl <- makeCluster(CORES, type = "PSOCK")
REPO <- getwd()
clusterExport(cl, "REPO")
invisible(clusterEvalQ(cl, {
  setwd(REPO)
  suppressMessages({ library(tidyverse); library(ranger); library(mgcv) })
  source("scripts/functions.R")
}))
clusterExport(cl, c("TT", "TM", "NEED", "PARTS", "predict_one", "cell_skill", "one_shuffle"))
null <- bind_rows(parLapplyLB(cl, seq_len(N_SHUFFLE), one_shuffle))
stopCluster(cl)
cat(sprintf("%d shuffles on %d cores in %.1f min\n", N_SHUFFLE, CORES,
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))

res <- best %>% rename(observed = skill) %>%
  inner_join(null, by = c("rung", "part", "model")) %>%
  group_by(rung, part, model, observed) %>%
  summarise(n_shuffles = n(), null_mean = mean(skill), p = mean(skill >= observed),
            .groups = "drop")
stopifnot(nrow(res) == 24, all(res$n_shuffles == N_SHUFFLE))
saveRDS(res, "data/randomization_test.rds")

LAB <- c(ab = "abundance", tr_global = "Global", tr_1 = "DBO 1", tr_2 = "DBO 2", tr_3 = "DBO 3",
         st = "station")
print(as.data.frame(res %>%
  mutate(rung = factor(rung, c("family", "class", "total", "richness")), part = factor(LAB[part], LAB)) %>%
  arrange(rung, part) %>%
  transmute(response = rung, cell = part, best = model, observed = round(observed, 3),
            null_mean = round(null_mean, 3), p = round(p, 3),
            sig = ifelse(p < 0.05, "*", ""))), row.names = FALSE)
cat("\nsaved -> data/randomization_test.rds\n")
