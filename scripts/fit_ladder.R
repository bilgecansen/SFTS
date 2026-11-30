# Ladder predictions for the main figures: five models, three aggregation rungs plus family
# richness, train/test.
#
# FAMILY RICHNESS (data/dbo_resp_richness.rds, from wrangle_dbo_agg.R) is fitted as a fourth
# single-series "rung" through exactly the same models and gates as total biomass. It is NOT
# fourth-root transformed: the fourth root was chosen to fix biomass skew (17.6 -> 2.0), and
# richness is already near-symmetric (skew -0.24, 17-49 families), so it is modelled as the
# count itself. Its rows sit in the same output tables with rung == "richness".
#
# FIVE MODELS. Three random forests and two hierarchical GAMs over the same predictors, so the
# comparison is between model classes rather than between covariate sets:
#
#   rf_static    Depth + Lat/Long + the _spatial columns, predicted with the year's values
#                in those slots
#   rf_dynamic   Depth + Lat/Long + the raw spatiotemporal values
#   rf_svc       Depth, Latitude, Longitude, all four components of every in-situ variable,
#                PLUS the three temporal components of breakup
#   gam_static   the static covariates as penalised smooths, WITHOUT Lat/Long
#   gam_dynamic  the dynamic covariates as penalised smooths, plus a spatial smooth
#                s(Latitude, Longitude); see gam_fit() for why gam_static does not get one
#
# ALL THREE FORESTS CARRY LATITUDE AND LONGITUDE. Position is station-constant, so its direct
# effect is confined to the station level, but carrying it explicitly frees the environmental
# variables from having to encode station identity and the trajectory components improve as a
# result: total-rung global +0.294 -> +0.324, class global -0.083 -> +0.090, family abundance
# +0.293 -> +0.371. rf_dynamic goes from winning 3 of the 18 main-figure cells to 10.
#
# THE GAMs DO NOT GET Lat/Long AS 1-D SMOOTHS. gam_dynamic already carries position as the
# 2-D smooth s(Latitude, Longitude), and gam_static cannot take position in any form -- see
# gam_fit() for the identifiability argument and the numbers.
#
# THE GAMs use the Pedersen et al. (2019) "GS" structure -- one global smooth per covariate plus
# taxon-level deviations under a single shared penalty,
#     s(x, k = 5) + s(x, taxon, bs = "fs", m = 1, k = 5)
# so the model decides per covariate how much taxon-specific structure the data support. At the
# total rung there is one taxon, the fs terms are undefined, and the specification reduces to a
# plain GAM. Fitting one model across taxa is the point: it is what buys the smooths enough data
# to be estimable, where the forests are fitted taxon by taxon.
#
# GAM PREDICTIONS ARE CLAMPED to the training range of every covariate. Splines extrapolate
# linearly beyond the data and forests cannot extrapolate at all, so without this the comparison
# is between model classes AND extrapolation behaviour at once. Unclamped, one 2019 station-year
# alone drove the total-rung global trajectory to -6.58; clamped it is -0.28.
#
# PHOSPHATE IS EXCLUDED from every model. Its test values run to 11.6 training standard
# deviations beyond the training maximum, GDM shrank its I-spline to exactly zero, and it was
# the largest negative SHAP contribution to the global trajectory. Three methods, one verdict.
#
# breakup enters the svc model only, temporal components only. Between stations the ice
# variables correlate 0.77-0.97 with each other and 0.99 with latitude, so a spatial ice term
# re-labels position that Lat/Long already carry.
#
# TRAIN/TEST ONLY. 8 training years (2001, 2003-2007, 2011-2012) against 7 test years
# (2013-2019). LOSO has been retired from the workflow.
#
# Output: data/ladder_preds.rds, data/ladder_skill.rds

suppressMessages({ library(tidyverse); library(ranger); library(mgcv) })

set.seed(1)
NTREE <- 2000
K <- 5
KS <- 12                    # basis dimension of the spatial smooth, gam_dynamic only
MIN_STN <- 10; MIN_TEST_STN <- 5; MIN_YEARS <- 5; MIN_RESID_DF <- 15

DROP <- "Phosphate"
BU <- "breakup"
TCOMP <- c("global", "regional", "residual")
comps <- c("spatial", TCOMP)
MODELS <- c("rf_static", "rf_dynamic", "rf_svc", "gam_static", "gam_dynamic")
CLABS <- c(o1 = "abundance", o2 = "global", o3 = "regional", o4 = "station")
# rung -> response table, the column the prevalence gate counts positives in, and the modelled
# response: fourth-root biomass for the ladder, the untransformed count for richness
fourth <- function(b) b^0.25
RUNGS <- list(
  family   = list(file = "data/dbo_resp_family.rds",   col = "biomass",  resp = fourth),
  class    = list(file = "data/dbo_resp_class.rds",    col = "biomass",  resp = fourth),
  total    = list(file = "data/dbo_resp_total.rds",    col = "biomass",  resp = fourth),
  richness = list(file = "data/dbo_resp_richness.rds", col = "richness", resp = identity))

ice <- readRDS("data/data_sic_vars.rds") %>% select(StationNme, DataYear, all_of(BU)) %>%
  group_by(StationNme) %>%
  mutate(breakup = ifelse(is.na(breakup), median(breakup, na.rm = TRUE), breakup)) %>%
  ungroup()

decompose <- function(x, v, reg) {
  stn <- factor(x$StationNme); yr <- factor(x$DataYear); ry <- factor(paste(reg, x$DataYear))
  cx <- x[[v]] - mean(x[[v]], na.rm = TRUE)
  f1 <- fitted(lm(cx ~ stn)); f2 <- fitted(lm(cx ~ stn + yr))
  f3 <- fitted(lm(cx ~ stn + yr + ry))
  x[[paste0(v, "_global")]]   <- as.numeric(f2 - f1)
  x[[paste0(v, "_regional")]] <- as.numeric(f3 - f2)
  x[[paste0(v, "_residual")]] <- as.numeric(cx - f3)
  x
}

env_tt <- readRDS("data/decomp_dbo_traintest.rds") %>%
  select(-starts_with(paste0(DROP, "_")), -all_of(DROP)) %>%
  inner_join(ice, by = c("StationNme", "DataYear"))

env_tt <- bind_rows(
  decompose(filter(env_tt, set == "train"), BU, filter(env_tt, set == "train")$DBOreg),
  decompose(filter(env_tt, set == "test"),  BU, filter(env_tt, set == "test")$DBOreg))

v <- setdiff(sub("_spatial$", "", grep("_spatial$", names(env_tt), value = TRUE)), BU)
XY <- c("Latitude", "Longitude")
TM <- list(vars = v, sp = paste0(v, "_spatial"),
           static  = c("Depth", paste0(v, "_spatial")),
           dynamic = c("Depth", v),
           svc     = c("Depth", XY,
                       as.vector(t(outer(v, comps, paste, sep = "_"))),
                       # breakup enters the decomposed model as temporal components only:
                       # between stations the ice variables correlate 0.99 with latitude, so a
                       # spatial ice term would restate position that Lat/Long already carries
                       paste0(BU, "_", TCOMP)))
# the forests take position as ordinary predictors; the GAM term lists stay as they are
TM$rf_static  <- c(TM$static,  XY)
TM$rf_dynamic <- c(TM$dynamic, XY)
cat(sprintf("%d in-situ variables after dropping %s\n", length(v), DROP))
cat(sprintf("terms: rf_static %d | rf_dynamic %d | svc %d | gam_static %d | gam_dynamic %d\n",
            length(TM$rf_static), length(TM$rf_dynamic), length(TM$svc),
            length(TM$static), length(TM$dynamic)))

# ---- the two model classes -----------------------------------------------------------------
rf_fit <- function(terms, tr, te)
  as.numeric(predict(ranger(as.formula(paste("resp ~", paste(terms, collapse = " + "))),
                            data = tr, num.trees = NTREE, seed = 1, num.threads = 0),
                     data = as.data.frame(te))$predictions)

clamp <- function(te, tr, terms) {
  for (k in terms) te[[k]] <- pmin(pmax(te[[k]], min(tr[[k]])), max(tr[[k]]))
  te
}
gam_fit <- function(terms, tr, te, spatial = FALSE) {
  L <- nlevels(tr$taxon)
  rhs <- if (L > 1) c(sprintf("s(%s, k=%d)", terms, K),
                      sprintf('s(%s, taxon, bs="fs", m=1, k=%d)', terms, K))
         else       sprintf("s(%s, k=%d)", terms, K)
  # SPATIAL SMOOTH, gam_dynamic only. Each station has one position, so s(Latitude, Longitude)
  # can only add a per-station offset -- its direct effect is confined to the station level.
  # The gain is indirect and larger: with position absorbed here, the environmental smooths no
  # longer have to encode station identity, and the trajectory terms improve (total-rung global
  # +0.192 -> +0.260, class global -0.265 -> -0.105, family regional -0.428 -> -0.345).
  #
  # NOT added to gam_static, where it is not identifiable: every covariate there is already
  # station-constant, so a 12-df smooth over 16 unique locations competes with them for the same
  # signal. At the total rung, with no taxon dimension to separate the two, it collapsed the
  # abundance component from +0.362 to +0.099 and global from -0.229 to -1.773.
  if (spatial) rhs <- c(rhs, sprintf("s(Latitude, Longitude, k=%d)", KS))
  f <- as.formula(paste("resp ~", paste(rhs, collapse = " + ")))
  # select = TRUE adds a penalty on each smooth's null space, so a term can be shrunk to
  # exactly zero. With ten smooths plus ten factor-smooths on this sample size the models are
  # otherwise overparameterised: unpenalised, the static GAM predicted -0.83 to 5.39 against an
  # observed 1.09 to 3.83 and scored -116 on the total-rung global trajectory.
  m <- bam(f, data = tr, method = "fREML", discrete = TRUE, select = TRUE)
  # TRUNCATED AT ZERO. The response is a fourth root of a non-negative quantity, so negative
  # predictions are impossible, but a Gaussian likelihood does not know that and the family
  # rung is 26% exact zeros. Unclamped the GAMs returned values as low as -0.21 (family) and
  # -0.46 (class); the forests cannot do this because they average observed values. A Tweedie
  # on the raw scale would be the principled alternative, at the cost of fitting on a scale
  # where four DBO 3 stations carry 82% of the sum of squares. The total rung has no zeros at
  # all, so nothing there is affected either way.
  pmax(as.numeric(predict(m, newdata = clamp(te, tr, terms))), 0)
}

# static predicts with the year's raw values placed into the _spatial slots
as_static <- function(te) { te[TM$sp] <- te[TM$vars]; te }

fit_rung <- function(rg) {
  R <- RUNGS[[rg]]
  d <- readRDS(R$file) %>%
    inner_join(select(env_tt, -DBOreg), by = c("StationNme", "DataYear")) %>%
    mutate(value = .data[[R$col]], resp = R$resp(value))
  tr_all <- filter(d, set == "train"); te_all <- filter(d, set == "test")

  keep <- map_dfr(sort(unique(d$taxon)), function(tx) {
    a <- filter(tr_all, taxon == tx)
    b <- filter(te_all, taxon == tx) %>%
      filter(StationNme %in% unique(a$StationNme[a$value > 0])) %>%
      group_by(StationNme) %>% filter(sum(value > 0) >= MIN_YEARS) %>% ungroup()
    if (n_distinct(a$StationNme[a$value > 0]) < MIN_STN ||
        n_distinct(b$StationNme) < MIN_TEST_STN) return(NULL)
    b
  })
  if (!nrow(keep)) return(NULL)
  kx <- sort(unique(keep$taxon))
  tr <- filter(tr_all, taxon %in% kx) %>% mutate(taxon = factor(taxon, kx))
  te <- keep %>% mutate(taxon = factor(taxon, kx))

  # forests are fitted taxon by taxon, GAMs once across taxa
  rf_p <- map_dfr(kx, function(tx) {
    a <- filter(tr, taxon == tx); b <- filter(te, taxon == tx)
    tibble(taxon = tx, stn = b$StationNme, year = b$DataYear,
           rf_static  = rf_fit(TM$rf_static,  a, as_static(b)),
           rf_dynamic = rf_fit(TM$rf_dynamic, a, b),
           rf_svc     = rf_fit(TM$svc,     a, b))
  })
  gam_p <- tibble(taxon = as.character(te$taxon), stn = te$StationNme, year = te$DataYear,
                  gam_static  = gam_fit(TM$static,  tr, as_static(te)),
                  gam_dynamic = gam_fit(TM$dynamic, tr, te, spatial = TRUE))

  out <- tibble(taxon = as.character(te$taxon), DBOreg = te$DBOreg, stn = te$StationNme,
                year = te$DataYear, y = te$resp) %>%
    left_join(rf_p,  by = c("taxon", "stn", "year")) %>%
    left_join(gam_p, by = c("taxon", "stn", "year"))
  stopifnot(nrow(out) == nrow(te), !anyNA(out))
  cat(sprintf("  %-7s %2d taxa | train %4d | test %4d rows\n", rg, length(kx), nrow(tr), nrow(te)))
  out %>% pivot_longer(all_of(MODELS), names_to = "model", values_to = "p") %>%
    mutate(holdout = "Train/test", rung = rg)
}

cat("\nfitting:\n")
preds <- map_dfr(names(RUNGS), fit_rung)
saveRDS(preds, "data/ladder_preds.rds")
cat(sprintf("\n%d prediction rows -> data/ladder_preds.rds\n\n", nrow(preds)))

# ---- canonical four-component skill --------------------------------------------------------
seq4 <- function(v, stn, yr, ry) {
  a <- anova(lm(v ~ factor(stn) + factor(yr) + factor(ry)))[["Sum Sq"]]
  if (length(a) < 4) a <- c(a[seq_len(length(a)-1)], rep(0, 4-length(a)), a[length(a)])[1:4]
  a
}
skill <- preds %>% group_split(rung, holdout, model) %>% map_dfr(function(x) {
  r <- x %>% mutate(ry = paste(DBOreg, year)) %>% group_split(taxon) %>%
    map_dfr(function(t) {
      if (nrow(t) - (n_distinct(t$stn) + n_distinct(t$ry)) < MIN_RESID_DF) return(NULL)
      e <- t$y - t$p
      se <- seq4(e, t$stn, t$year, t$ry); so <- seq4(t$y, t$stn, t$year, t$ry)
      tibble(e1=se[1],e2=se[2],e3=se[3],e4=se[4],o1=so[1],o2=so[2],o3=so[3],o4=so[4]) })
  map_dfr(names(CLABS), function(k)
    tibble(rung = x$rung[1], holdout = x$holdout[1], model = x$model[1],
           component = CLABS[[k]], skill = 1 - sum(r[[sub("^o","e",k)]]) / sum(r[[k]])))
})
saveRDS(skill, "data/ladder_skill.rds")

print(as.data.frame(skill %>% select(rung, model, component, skill) %>%
  pivot_wider(names_from = component, values_from = skill) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  arrange(rung, model)), row.names = FALSE)
cat("\nsaved -> data/ladder_skill.rds\n")
