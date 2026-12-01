# 06  Beta richness: community turnover with Generalized Dissimilarity Modelling (GDM).
# Complementary to the single-taxon random-forest analysis: predicts COMPOSITIONAL
# TURNOVER between pairs of station-years rather than one taxon's biomass.
#
# Family level only, 57 families (data/dbo_family.csv). Sites, environment and breakup come from
# data/dbo_env.csv.
#
# TWO MODELS, both ordinary GDMs, each fitted and tested on its own class of site pairs:
#   SPATIAL TURNOVER  : pairs = same year, different station. Predictors are the 11 raw
#                       environmental variables + breakup + Depth, with geographic distance
#                       (geo = TRUE). The standard spatial-turnover GDM, pooled across
#                       years.
#   TEMPORAL TURNOVER : pairs = same station, different year. Predictors are the 11 raw
#                       environmental variables + breakup. Depth and geographic distance are
#                       CONSTANT within a station, so their pairwise difference is
#                       identically zero and they carry no information here -- they are
#                       dropped rather than fitted as inert splines (geo = FALSE).
#
# SEA ICE. breakup -- the day of year on which the longest continuous ice run ends, from
# data/dbo_env.csv -- enters RAW alongside the in-situ variables. It needs no
# decomposition here because the pair structure already separates the two dimensions:
# spatial pairs are same-year so only between-station differences in breakup contribute,
# and temporal pairs are same-station so only within-station differences do. That is the
# same separation the random-forest analysis achieves by withholding breakup_spatial.
# SLIP1 and SLIP2 had no ice at all in 2018, so their breakup is undefined and takes the
# station median over 2001-2019 (set when dbo_env.csv was built) -- two station-years of 226.
#
# The environment enters RAW in both models, so the four-component decomposition does not reach
# this script.
#
# Response: Bray-Curtis dissimilarity on FOURTH-ROOT biomass -- the same scale as the
# random-forest analysis, and the benthic convention.
#
# ONE HOLDOUT, applied at the UNIT level (every pair touching a held-out unit is removed; each
# station-year sits in ~240 pairs, so random pair holdout would leak): the 16 sampled years are
# split at 2012/2013, 9 training years (2000, 2001, 2003-2007, 2011-2012) against 7 test years
# (2013-2019), and a pair must have both members inside one block. LOSO has been retired from
# the workflow.
#
# Metric: skill = 1 - SSE / SS_obs, with SS_obs taken about the MEAN OBSERVED
# DISSIMILARITY of the test pairs. That null matters: sampling noise puts an unknown
# floor under temporal dissimilarity, so scoring against the mean asks whether the model
# explains VARIATION in turnover rather than its absolute level. Correlation and RMSE are
# reported alongside.
#
# Output: data/beta_richness_results.rds, data/beta_richness_preds.rds -> scripts/08_plot_figures.R
# (fig5)

suppressMessages({
  library(gdm)
  library(tidyverse)
  library(vegan)
})

set.seed(1)
# Phosphate excluded, as everywhere in the workflow.
base <- c("Temp", "Salinity", "integchla", "sedchla", "Ammonia",
          "NiTriTra", "Silicate", "phigte5", "TOC", "cn")
ICE <- "breakup"
ENV <- c(base, ICE)
CUT <- 2012                        # last training year, as in 01

# one row per station-year; breakup already carries the station median where there was no ice
env <- read_csv("data/dbo_env.csv", show_col_types = FALSE) %>%
  mutate(DBOreg = as.character(DBOreg))

# ---- site table -----------------------------------------------------------------------
key <- env %>% distinct(StationNme, DataYear) %>% arrange(StationNme, DataYear)
sites <- env %>%
  select(StationNme, DataYear, DBOreg, Latitude, Longitude, Depth, all_of(base), all_of(ICE))
sord <- key %>% inner_join(sites, by = c("StationNme", "DataYear")) %>% as.data.frame()
stopifnot(nrow(sord) == nrow(key), !anyNA(sord[ENV]))

yrs <- sort(unique(sord$DataYear))
TRAIN_YRS <- yrs[yrs <= CUT]; TEST_YRS <- yrs[yrs > CUT]

# ---- community matrix, Bray-Curtis, and the pair table --------------------------------
comm <- read_csv("data/dbo_family.csv", show_col_types = FALSE) %>% mutate(v = biomass^0.25) %>%
  select(StationNme, DataYear, family, v) %>%
  pivot_wider(names_from = family, values_from = v, values_fill = 0) %>%
  right_join(key, by = c("StationNme", "DataYear")) %>%
  arrange(StationNme, DataYear) %>% mutate(across(-(1:2), ~ replace_na(.x, 0)))
stopifnot(identical(paste(comm$StationNme, comm$DataYear),
                    paste(sord$StationNme, sord$DataYear)))
D <- as.matrix(vegdist(as.matrix(comm[, -(1:2)]), method = "bray"))

ij <- t(combn(nrow(sord), 2))
pairs_all <- tibble(ki = ij[, 1], kj = ij[, 2],
    distance = D[cbind(ij[, 1], ij[, 2])],
    s1 = sord$StationNme[ki], s2 = sord$StationNme[kj],
    y1 = sord$DataYear[ki],   y2 = sord$DataYear[kj]) %>%
  mutate(cls = case_when(y1 == y2 & s1 != s2 ~ "spatial",
                         s1 == s2 & y1 != y2 ~ "temporal",
                         TRUE ~ "spatiotemporal"),
         pair_id = paste(ki, kj),
         # region labels, carried through to the saved predictions purely for plotting --
         # DBOreg is never a GDM predictor (gdm_table selects only the requested vars)
         r1 = sord$DBOreg[ki], r2 = sord$DBOreg[kj],
         regpair = ifelse(r1 == r2, paste0("Within DBO ", r1),
                          paste0("DBO ", pmin(r1, r2), " - DBO ", pmax(r1, r2))),
         kind = ifelse(r1 == r2, "Within region", "Between regions")) %>%
  filter(is.finite(distance))

cat(sprintf("train %d years (%s) | test %d years (%s)\n",
    length(TRAIN_YRS), paste(range(TRAIN_YRS), collapse = "-"),
    length(TEST_YRS),  paste(range(TEST_YRS),  collapse = "-")))
cat(sprintf("%d station-years, %d pairs (spatial %d, temporal %d, spatiotemporal %d), mean BC %.3f\n\n",
    nrow(sord), nrow(pairs_all), sum(pairs_all$cls == "spatial"),
    sum(pairs_all$cls == "temporal"), sum(pairs_all$cls == "spatiotemporal"),
    mean(pairs_all$distance)))

# NOTE: rownames MUST be reset. Indexing sord by repeated row indices yields mangled
# rownames ("15", "15.1", ...), and gdm() SEGFAULTS on those in its C code rather than
# raising a catchable R error -- the values are otherwise identical.
gdm_table <- function(pr, vars) {
  v1 <- sord[pr$ki, vars, drop = FALSE]; names(v1) <- paste0("s1.", vars)
  v2 <- sord[pr$kj, vars, drop = FALSE]; names(v2) <- paste0("s2.", vars)
  rownames(v1) <- NULL; rownames(v2) <- NULL
  out <- data.frame(distance = pr$distance, weights = 1,
    s1.xCoord = sord$Longitude[pr$ki], s1.yCoord = sord$Latitude[pr$ki],
    s2.xCoord = sord$Longitude[pr$kj], s2.yCoord = sord$Latitude[pr$kj],
    v1, v2, check.names = FALSE)
  rownames(out) <- NULL
  class(out) <- c("gdmData", "data.frame")
  out
}

MODELS <- list(
  `Spatial turnover`  = list(cls = "spatial",  vars = c(ENV, "Depth"), geo = TRUE),
  `Temporal turnover` = list(cls = "temporal", vars = ENV,             geo = FALSE))

fit_predict <- function(spec, trp, tep) {
  if (nrow(trp) < 60 || nrow(tep) < 5) return(NULL)
  vars <- spec$vars[map_lgl(spec$vars, function(v)
    sd(c(sord[[v]][trp$ki], sord[[v]][trp$kj]), na.rm = TRUE) > 1e-10)]
  if (!length(vars)) return(NULL)
  m <- tryCatch(gdm(gdm_table(trp, vars), geo = spec$geo), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  p <- tryCatch(predict(m, gdm_table(tep, vars)), error = function(e) NULL)
  if (is.null(p)) return(NULL)
  tibble(pair_id = tep$pair_id, obs = tep$distance, pred = as.numeric(p),
         n_train = nrow(trp), dev = m$explained)
}

# each pair scored once (a pair can only appear in one block, so this is now a no-op guard)
dedup <- function(d) d %>% group_by(pair_id) %>%
  summarise(obs = first(obs), pred = mean(pred), n_rep = n(), .groups = "drop")
score <- function(u, n_scored) tibble(n_pairs = nrow(u), n_scored = n_scored,
  skill = 1 - sum((u$obs - u$pred)^2) / sum((u$obs - mean(u$obs))^2),
  r = suppressWarnings(cor(u$obs, u$pred)),
  rmse = sqrt(mean((u$obs - u$pred)^2)))

# ======================= TRAIN / TEST ==================================================
tt <- map(names(MODELS), function(nm) {
  spec <- MODELS[[nm]]
  cls_pairs <- filter(pairs_all, cls == spec$cls)
  trp <- filter(cls_pairs, y1 %in% TRAIN_YRS, y2 %in% TRAIN_YRS)
  tep <- filter(cls_pairs, y1 %in% TEST_YRS,  y2 %in% TEST_YRS)
  r <- fit_predict(spec, trp, tep); if (is.null(r)) return(NULL)
  u <- dedup(r)
  list(summary = bind_cols(tibble(model = nm, holdout = "Train/test"), score(u, nrow(r)),
                           tibble(mean_dev = round(r$dev[1], 1))),
       preds = mutate(u, model = nm, holdout = "Train/test"))
})

all <- tt[!map_lgl(tt, is.null)]
res <- map_dfr(all, "summary")
saveRDS(res, "archive/data/beta_richness_results.rds")
saveRDS(map_dfr(all, "preds") %>%
          left_join(distinct(pairs_all, pair_id, cls, regpair, kind), by = "pair_id"),
        "archive/data/beta_richness_preds.rds")

cat("=== GDM community turnover: predictive performance ===\n")
cat(sprintf("%-18s %-12s %8s %9s %8s %8s %8s\n",
    "model", "holdout", "n pairs", "n scored", "skill", "r", "rmse"))
pwalk(res, function(model, holdout, n_pairs, n_scored, skill, r, rmse, mean_dev)
  cat(sprintf("%-18s %-12s %8d %9d %+8.3f %+8.3f %8.3f\n",
      model, holdout, n_pairs, n_scored, skill, r, rmse)))
cat("\nsaved -> archive/data/beta_richness_results.rds, archive/data/beta_richness_preds.rds\n")
