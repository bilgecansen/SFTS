# Shared model code for the four single-response scripts:
#
#   02_fit_family_biomass.R   03_fit_class_biomass.R   04_fit_total_biomass.R
#   05_fit_alpha_richness.R
#
# Each sources this file, calls setup_env() once, and passes its own response table to
# fit_response(). Nothing here reads a response or writes a file.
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
# so the model decides per covariate how much taxon-specific structure the data support. For a
# single series (total biomass, richness) the fs terms are undefined and the specification
# reduces to a plain GAM. Fitting one model across taxa is the point: it is what buys the smooths
# enough data to be estimable, where the forests are fitted taxon by taxon.
#
# GAM PREDICTIONS ARE CLAMPED to the training range of every covariate. Splines extrapolate
# linearly beyond the data and forests cannot extrapolate at all, so without this the comparison
# is between model classes AND extrapolation behaviour at once. Unclamped, one 2019 station-year
# alone drove the total-rung global trajectory to -6.58; clamped it is -0.28.
#
# PHOSPHATE IS EXCLUDED from every model. Its test values run to 11.6 training standard
# deviations beyond the training maximum, and GDM shrank its I-spline to exactly zero.
#
# breakup enters the svc model only, temporal components only. Between stations the ice
# variables correlate 0.77-0.97 with each other and 0.99 with latitude, so a spatial ice term
# re-labels position that Lat/Long already carry.
#
# TRAIN/TEST ONLY. 9 training years (2000, 2001, 2003-2007, 2011-2012) against 7 test years
# (2013-2019), as set in 01_wrangle_dbo_decomp_traintest.R.
#
# GATES (fit_response). A taxon is modelled if it is positive at >= MIN_STN training stations.
# It is scored at the test stations where it was positive in training and positive in
# >= MIN_YEARS test years, and only if there are >= MIN_TEST_STN such stations.
#
# SKILL (skill_of). Sequential projections station -> year -> region:year -> residual of the
# error and of the observations, giving the abundance distribution and the global, regional and
# station trajectories; skill = 1 - SSE / SS_obs per component, pooled over taxa.

suppressMessages({ library(tidyverse); library(ranger); library(mgcv); library(treeshap) })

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

rd <- function(f) read_csv(file.path("data", f), show_col_types = FALSE)
fourth <- function(b) b^0.25

# ---- environment -----------------------------------------------------------------------------
# data/decomp_dbo_traintest.rds (from 01) plus breakup from data/dbo_env.csv, decomposed within
# each block into its three temporal components. Returns the station-year table and the term
# list of every model.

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

setup_env <- function() {
  # breakup; a station with no ice that year already carries its 2001-2019 median
  ice <- rd("dbo_env.csv") %>% select(StationNme, DataYear, all_of(BU))
  stopifnot(!anyNA(ice[[BU]]))

  env <- readRDS("data/decomp_dbo_traintest.rds") %>%
    select(-starts_with(paste0(DROP, "_")), -all_of(DROP)) %>%
    inner_join(ice, by = c("StationNme", "DataYear"))
  env <- bind_rows(
    decompose(filter(env, set == "train"), BU, filter(env, set == "train")$DBOreg),
    decompose(filter(env, set == "test"),  BU, filter(env, set == "test")$DBOreg))

  v <- setdiff(sub("_spatial$", "", grep("_spatial$", names(env), value = TRUE)), BU)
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
  list(env = env, TM = TM)
}

# static predicts with the year's raw values placed into the _spatial slots
as_static <- function(x, TM) { x[TM$sp] <- x[TM$vars]; x }

# ---- the two model classes -------------------------------------------------------------------

# A forest's test-block predictions.
rf_fit <- function(terms, tr, te) {
  m <- ranger(as.formula(paste("resp ~", paste(terms, collapse = " + "))),
              data = tr, num.trees = NTREE, seed = 1, num.threads = 0)
  as.numeric(predict(m, data = as.data.frame(te))$predictions)
}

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

# ---- the training and test tables of one response, after the gates ---------------------------
#
#   d      the response table: StationNme, DataYear, taxon, and the value column `col`
#   resp   the transform of `col` that is modelled
#
# Returns tr and te, with taxon as a factor over the taxa that pass. Used by fit_response() and
# by 07_randomization_test.R, so both see exactly the same rows.

prep_response <- function(d, col, resp, E) {
  d <- d %>%
    inner_join(E$env, by = c("StationNme", "DataYear")) %>%
    mutate(value = .data[[col]], resp = resp(value))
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
  stopifnot(nrow(keep) > 0)
  kx <- sort(unique(keep$taxon))
  list(tr = filter(tr_all, taxon %in% kx) %>% mutate(taxon = factor(taxon, kx)),
       te = keep %>% mutate(taxon = factor(taxon, kx)))
}

# ---- one response through all five models ----------------------------------------------------
#
#   rung   its label in the output tables (family, class, total, richness)
#   (d, col, resp as prep_response)
#
# Returns preds: test-block predictions, long over MODELS.

fit_response <- function(d, rung, col, resp, E) {
  TM <- E$TM
  tt <- prep_response(d, col, resp, E)
  tr <- tt$tr; te <- tt$te
  kx <- levels(tr$taxon)

  # forests are fitted taxon by taxon, GAMs once across taxa
  rf_p <- map_dfr(kx, function(tx) {
    a <- filter(tr, taxon == tx); b <- filter(te, taxon == tx)
    tibble(taxon = tx, stn = b$StationNme, year = b$DataYear,
           rf_static  = rf_fit(TM$rf_static,  a, as_static(b, TM)),
           rf_dynamic = rf_fit(TM$rf_dynamic, a, b),
           rf_svc     = rf_fit(TM$svc,        a, b))
  })
  gam_p <- tibble(taxon = as.character(te$taxon), stn = te$StationNme, year = te$DataYear,
                  gam_static  = gam_fit(TM$static,  tr, as_static(te, TM)),
                  gam_dynamic = gam_fit(TM$dynamic, tr, te, spatial = TRUE))

  out <- tibble(taxon = as.character(te$taxon), DBOreg = te$DBOreg, stn = te$StationNme,
                year = te$DataYear, y = te$resp) %>%
    left_join(rf_p,  by = c("taxon", "stn", "year")) %>%
    left_join(gam_p, by = c("taxon", "stn", "year"))
  stopifnot(nrow(out) == nrow(te), !anyNA(out))
  cat(sprintf("  %-8s %2d taxa | train %4d | test %4d rows\n", rung, length(kx), nrow(tr), nrow(te)))

  list(preds = out %>% pivot_longer(all_of(MODELS), names_to = "model", values_to = "p") %>%
         mutate(holdout = "Train/test", rung = rung))
}

# ---- canonical four-component skill ----------------------------------------------------------
seq4 <- function(v, stn, yr, ry) {
  a <- anova(lm(v ~ factor(stn) + factor(yr) + factor(ry)))[["Sum Sq"]]
  if (length(a) < 4) a <- c(a[seq_len(length(a)-1)], rep(0, 4-length(a)), a[length(a)])[1:4]
  a
}
skill_of <- function(preds) preds %>% group_split(rung, holdout, model) %>% map_dfr(function(x) {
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

# ---- SHAP values of the dynamic forest on the test block ------------------------------------------
# TreeSHAP of rf_dynamic for every test row of a single-series response (total biomass, richness):
# the same forest fit_response() fits (same rows, terms, seed and trees), so p equals the saved
# rf_dynamic prediction. Background = the training rows. Each prediction splits exactly into a
# baseline plus one value per feature, p = base + sum(phi). Drawn as figS3 and figS4.
shap_rf_dynamic <- function(d, col, resp, E) {
  terms <- E$TM$rf_dynamic
  tt <- prep_response(d, col, resp, E)
  tr <- tt$tr; te <- tt$te
  stopifnot(nlevels(tr$taxon) == 1)
  m <- ranger(as.formula(paste("resp ~", paste(terms, collapse = " + "))),
              data = tr, num.trees = NTREE, seed = 1, num.threads = 0)
  p <- as.numeric(predict(m, data = as.data.frame(te))$predictions)
  sh <- as.matrix(treeshap(ranger.unify(m, as.data.frame(tr[terms])), as.data.frame(te[terms]),
                           verbose = FALSE)$shaps)[, terms, drop = FALSE]
  base <- p - rowSums(sh)
  stopifnot(diff(range(base)) < 1e-8)                 # one baseline for the whole test block
  as_tibble(sh) %>%
    mutate(stn = te$StationNme, DBOreg = te$DBOreg, year = te$DataYear, y = te$resp, p = p,
           base = base) %>%
    pivot_longer(all_of(terms), names_to = "feature", values_to = "phi")
}

# save data/<name>_shap_rf_dynamic.rds
save_shap <- function(sh, name) {
  f <- sprintf("data/%s_shap_rf_dynamic.rds", name)
  saveRDS(sh, f)
  cat(sprintf("saved -> %s (%d test rows x %d features)\n", f, n_distinct(paste(sh$stn, sh$year)),
              n_distinct(sh$feature)))
}

# save data/<name>_preds.rds and data/<name>_skill.rds, and print the skill table
save_response <- function(res, name) {
  f_p <- sprintf("data/%s_preds.rds", name); f_s <- sprintf("data/%s_skill.rds", name)
  saveRDS(res$preds, f_p)
  skill <- skill_of(res$preds)
  saveRDS(skill, f_s)
  print(as.data.frame(skill %>% select(model, component, skill) %>%
    pivot_wider(names_from = component, values_from = skill) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
  cat(sprintf("\nsaved -> %s (%d rows), %s\n", f_p, nrow(res$preds), f_s))
  invisible(skill)
}
