# Shared model code for the four single-response scripts:
#
#   02_fit_family_biomass.R   03_fit_class_biomass.R   04_fit_total_biomass.R
#   05_fit_alpha_richness.R
#
# Each sources this file, calls setup_env() once, passes its own response table to
# fit_response(), and saves the results with save_response() and save_result(). Every number a
# figure shows is computed here; 08_plot_figures.R only reads the saved tables.
#
# FIVE MODELS. Three random forests and two hierarchical GAMs over the same predictors, so the
# comparison is between model classes rather than between covariate sets:
#
#   rf_static    Depth + Lat/Long + the _spatial columns, predicted with the year's values
#                in those slots
#
#   rf_dynamic   Depth + Lat/Long + the raw spatiotemporal values
#
#   rf_svc       Depth+ Lat/Long + all four components of every in-situ variable +
#                the three temporal components of ice breakup
#
#   gam_static   the static covariates as penalised smooths, WITHOUT Lat/Long
#
#   gam_dynamic  the dynamic covariates as penalised smooths, plus a spatial smooth
#                s(Latitude, Longitude)

# ALL THREE FORESTS CARRY LATITUDE AND LONGITUDE. Position is station-constant, so its direct
# effect is confined to the station level, but carrying it explicitly frees the environmental
# variables from having to encode station identity and the trajectory components improve as a
# result.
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
# reduces to a plain GAM.
#
# GAM PREDICTIONS ARE CLAMPED to the training range of every covariate.
#
# PHOSPHATE IS EXCLUDED from every model. Its test values run to 11.6 training standard
# deviations beyond the training maximum, and GDM shrank its I-spline to exactly zero.
#
# Ice breakup enters the svc model only, temporal components only. Between stations the ice
# variables correlate 0.77-0.97 with each other and 0.99 with latitude, so a spatial ice term
# re-labels position that Lat/Long already carry.
#
# TRAIN/TEST ONLY. 9 training years (2000, 2001, 2003-2007, 2011-2012) against 7 test years
# (2013-2019), as set in 01_wrangle_dbo_decomp_traintest.R.
#
# INCLUSION CRITERIA (prep_response). A taxon is modelled if it is positive at >= MIN_STN
# training stations. It is scored at the test stations where it was positive in training and
# positive in >= MIN_YEARS test years, and only if there are >= MIN_TEST_STN such stations.
#
# SKILL (skill_of). Sequential projections station -> year -> region:year -> residual of the
# error and of the observations (four_parts), giving the spatial distribution and the global,
# regional and station trajectories, with the regional trajectory split by region;
# skill = 1 - SSE / SS_obs per part, pooled over taxa.

suppressMessages({
  library(tidyverse)
  library(ranger)
  library(mgcv)
  library(treeshap)
})

set.seed(1)
NTREE <- 2000
K <- 5
KS <- 12 # basis dimension of the spatial smooth, gam_dynamic only
MIN_STN <- 10
MIN_TEST_STN <- 5
MIN_YEARS <- 5
MIN_RESID_DF <- 15

DROP <- "Phosphate"
BU <- "breakup"
TCOMP <- c("global", "regional", "residual")
comps <- c("spatial", TCOMP)
MODELS <- c("rf_static", "rf_dynamic", "rf_svc", "gam_static", "gam_dynamic")

# Reads one CSV file from the data folder.
#
# Inputs
#   f        the file name inside data/, e.g. "dbo_family.csv"
# Output
#   a tibble with the file's contents
rd <- function(f) read_csv(file.path("data", f), show_col_types = FALSE)

# The fourth-root transform, applied to biomass before modelling.
#
# Inputs
#   b        a numeric vector of non-negative values (biomass)
# Output
#   a numeric vector the length of b: each value to the power 1/4
fourth <- function(b) b^0.25

# Environment ------------------------------------------------------------------

# Splits one variable into its three temporal components within one block (training or test),
# by sequential projections station -> year -> region:year, as four_parts() does. Used for
# ice breakup, which is not in 01's table. No _spatial column is made: ice breakup enters the
# models through its temporal components only.
#
# Inputs
#   x        the station-year table of one block, with columns StationNme, DataYear and `v`
#   v        the name of the variable to split (a string, e.g. "breakup")
#   reg      the region ("1", "2" or "3") of each row of x
# Output
#   x with three new columns, <v>_global, <v>_regional and <v>_residual. The variable is
#   centred on its block mean before the split.
decompose <- function(x, v, reg) {
  stn <- factor(x$StationNme)
  yr <- factor(x$DataYear)
  ry <- factor(paste(reg, x$DataYear))
  cx <- x[[v]] - mean(x[[v]], na.rm = TRUE)
  f1 <- fitted(lm(cx ~ stn))
  f2 <- fitted(lm(cx ~ stn + yr))
  f3 <- fitted(lm(cx ~ stn + yr + ry))
  x[[paste0(v, "_global")]] <- as.numeric(f2 - f1)
  x[[paste0(v, "_regional")]] <- as.numeric(f3 - f2)
  x[[paste0(v, "_residual")]] <- as.numeric(cx - f3)
  x
}

# Builds the environmental table and the predictor lists of every model. Reads
# data/decomp_dbo_traintest.rds (from 01), drops phosphate, adds ice breakup from
# data/dbo_env.csv and splits ice breakup within each block with decompose().
#
# Inputs
#   none
# Output
#   a list with two elements:
#     env       the station-year table, one row per station and year in both blocks, with
#               columns set ("train" or "test"), StationNme, DataYear, DBOreg, Depth,
#               Latitude, Longitude, every variable raw and as its four components
#               (_spatial, _global, _regional, _residual), and ice breakup raw and as its three
#               temporal components
#     TM        the predictor names of every model, as character vectors: vars (the in-situ
#               variables), sp (their _spatial columns), static, dynamic, svc, rf_static and
#               rf_dynamic
setup_env <- function() {
  # ice breakup; a station with no ice that year already carries its 2000-2019 median
  ice <- rd("dbo_env.csv") %>%
    select(StationNme, DataYear, all_of(BU))
  stopifnot(!anyNA(ice[[BU]]))

  env <- readRDS("data/decomp_dbo_traintest.rds") %>%
    select(-starts_with(paste0(DROP, "_")), -all_of(DROP)) %>%
    inner_join(ice, by = c("StationNme", "DataYear"))
  env <- bind_rows(
    decompose(
      filter(env, set == "train"),
      BU,
      filter(env, set == "train")$DBOreg
    ),
    decompose(filter(env, set == "test"), BU, filter(env, set == "test")$DBOreg)
  )

  v <- setdiff(
    sub("_spatial$", "", grep("_spatial$", names(env), value = TRUE)),
    BU
  )
  XY <- c("Latitude", "Longitude")
  TM <- list(
    vars = v,
    sp = paste0(v, "_spatial"),
    static = c("Depth", paste0(v, "_spatial")),
    dynamic = c("Depth", v),
    svc = c(
      "Depth",
      XY,
      as.vector(t(outer(v, comps, paste, sep = "_"))),
      # ice breakup enters the decomposed model as temporal components only:
      # between stations the ice variables correlate 0.99 with latitude, so a
      # spatial ice term would restate position that Lat/Long already carries
      paste0(BU, "_", TCOMP)
    )
  )
  # the forests take position as ordinary predictors; the GAM term lists stay as they are
  TM$rf_static <- c(TM$static, XY)
  TM$rf_dynamic <- c(TM$dynamic, XY)
  list(env = env, TM = TM)
}

# Puts each row's raw values for its year into the _spatial columns. This is how the static
# models predict: trained on station means, predicting with the year's values.
#
# Inputs
#   x        a table of rows to predict, with the raw and _spatial columns of every variable
#   TM       the predictor lists, E$TM from setup_env()
# Output
#   x with each <variable>_spatial column replaced by the raw <variable> column
as_static <- function(x, TM) {
  x[TM$sp] <- x[TM$vars]
  x
}

# the two model classes --------------------------------------------------------

# Fits one random forest (NTREE trees, seed 1) to the training rows of one taxon and predicts
# the rows of te.
#
# Inputs
#   terms    the names of the predictor columns
#   tr       the training rows of one taxon, with the modelled response in column resp
#   te       the rows to predict, with the same predictor columns
# Output
#   a numeric vector of predictions, one per row of te, on the modelled scale
rf_fit <- function(terms, tr, te) {
  m <- ranger(
    as.formula(paste("resp ~", paste(terms, collapse = " + "))),
    data = tr,
    num.trees = NTREE,
    seed = 1,
    num.threads = 0
  )
  as.numeric(predict(m, data = as.data.frame(te))$predictions)
}

# Limits each predictor in te to the range it covers in tr, so a GAM is never asked to
# extend a smooth beyond the training data.
#
# Inputs
#   te       the rows to predict
#   tr       the training rows
#   terms    the names of the predictor columns to limit
# Output
#   te with every column in terms raised to its training minimum where below it and lowered to
#   its training maximum where above it
clamp <- function(te, tr, terms) {
  for (k in terms) {
    te[[k]] <- pmin(pmax(te[[k]], min(tr[[k]])), max(tr[[k]]))
  }
  te
}

# Fits one hierarchical GAM (the Pedersen et al. 2019 "GS" structure) to the training rows of
# all taxa at once and predicts the rows of te.
#
# Inputs
#   terms    the names of the predictor columns, each entered as a smooth
#   tr       the training rows of all taxa, with the modelled response in column resp and
#            taxon as a factor
#   te       the rows to predict, with the same predictor columns and taxon
#   spatial  TRUE adds the spatial smooth s(Latitude, Longitude) (gam_dynamic only)
# Output
#   a numeric vector of predictions, one per row of te, on the modelled scale and truncated
#   at zero
gam_fit <- function(terms, tr, te, spatial = FALSE) {
  L <- nlevels(tr$taxon)
  rhs <- if (L > 1) {
    c(
      sprintf("s(%s, k=%d)", terms, K),
      sprintf('s(%s, taxon, bs="fs", m=1, k=%d)', terms, K)
    )
  } else {
    sprintf("s(%s, k=%d)", terms, K)
  }
  # SPATIAL SMOOTH, gam_dynamic only. NOT added to gam_static, where it is not identifiable:
  # every covariate there is already station-constant, so a 12-df smooth over 16 unique
  # locations competes with them for the same signal.
  if (spatial) {
    rhs <- c(rhs, sprintf("s(Latitude, Longitude, k=%d)", KS))
  }

  f <- as.formula(paste("resp ~", paste(rhs, collapse = " + ")))

  # select = TRUE adds a penalty on each smooth's null space, so a term can be shrunk to
  # exactly zero. With ten smooths plus ten factor-smooths on this sample size the models are
  # otherwise overparameterised.
  m <- bam(f, data = tr, method = "fREML", discrete = TRUE, select = TRUE)

  # TRUNCATED AT ZERO. The response is a fourth root of a non-negative quantity, so negative
  # predictions are impossible, but a Gaussian likelihood does not know that and the family
  # rung is 26% exact zeros. Unclamped the GAMs returned values as low as -0.21 (family) and
  # -0.46 (class); the forests cannot do this because they average observed values.
  pmax(as.numeric(predict(m, newdata = clamp(te, tr, terms))), 0)
}

# The training and test tables of one response ---------------------------------

# Joins a response to the environmental table and applies the inclusion criteria. A taxon is
# modelled if it is positive at >= MIN_STN training stations. It is scored at the test
# stations where it was positive in training and positive in >= MIN_YEARS test years, and only
# if there are >= MIN_TEST_STN such stations. Used by fit_response(), trajectory_series(),
# shap_rf_dynamic() and 07_randomization_test.R, so all of them see exactly the same rows.
#
# Inputs
#   d        the response table, one row per station, year and taxon, with columns
#            StationNme, DataYear, taxon and `col` (a single-series response has one taxon)
#   col      the name of the value column in d (a string: "biomass" or "richness")
#   resp     the function applied to `col` before modelling: fourth for biomass, identity
#            for richness
#   E        the list from setup_env(): env (the environmental table) and TM (the predictor
#            lists)
# Output
#   a list with two elements. Each is a table of station-year rows joined to E$env, with the
#   raw value in column value, the modelled response in column resp, and taxon as a factor
#   over the taxa that pass:
#     tr        every training row of those taxa
#     te        the test rows that are scored
prep_response <- function(d, col, resp, E) {
  d <- d %>%
    inner_join(E$env, by = c("StationNme", "DataYear")) %>%
    mutate(value = .data[[col]], resp = resp(value))
  tr_all <- filter(d, set == "train")
  te_all <- filter(d, set == "test")

  keep <- map_dfr(sort(unique(d$taxon)), function(tx) {
    a <- filter(tr_all, taxon == tx)
    b <- filter(te_all, taxon == tx) %>%
      filter(StationNme %in% unique(a$StationNme[a$value > 0])) %>%
      group_by(StationNme) %>%
      filter(sum(value > 0) >= MIN_YEARS) %>%
      ungroup()
    if (
      n_distinct(a$StationNme[a$value > 0]) < MIN_STN ||
        n_distinct(b$StationNme) < MIN_TEST_STN
    ) {
      return(NULL)
    }
    b
  })
  stopifnot(nrow(keep) > 0)
  kx <- sort(unique(keep$taxon))
  list(
    tr = filter(tr_all, taxon %in% kx) %>% mutate(taxon = factor(taxon, kx)),
    te = keep %>% mutate(taxon = factor(taxon, kx))
  )
}

# One response through all five models -----------------------------------------

# Fits the five models to one response and predicts its test block: the forests taxon by
# taxon, the GAMs once across taxa.
#
# Inputs
#   d        the response table, one row per station, year and taxon, with columns
#            StationNme, DataYear, taxon and `col` (a single-series response has one taxon)
#   rung     the response's label in the output tables: "family", "class", "total" or
#            "richness"
#   col      the name of the value column in d (a string: "biomass" or "richness")
#   resp     the function applied to `col` before modelling: fourth for biomass, identity
#            for richness
#   E        the list from setup_env(): env (the environmental table) and TM (the predictor
#            lists)
# Output
#   a list with one element, preds: a tibble with one row per test row and model, and columns
#     taxon     the taxon (a single-series response has one)
#     DBOreg    the region ("1", "2" or "3")
#     stn       the station name
#     year      the sampling year
#     y         the observed value, on the modelled scale
#     model     one of MODELS
#     p         the predicted value, on the modelled scale
#     holdout   "Train/test"
#     rung      as given
fit_response <- function(d, rung, col, resp, E) {
  TM <- E$TM
  tt <- prep_response(d, col, resp, E)
  tr <- tt$tr
  te <- tt$te
  kx <- levels(tr$taxon)

  # forests are fitted taxon by taxon, GAMs once across taxa
  rf_p <- map_dfr(kx, function(tx) {
    a <- filter(tr, taxon == tx)
    b <- filter(te, taxon == tx)
    tibble(
      taxon = tx,
      stn = b$StationNme,
      year = b$DataYear,
      rf_static = rf_fit(TM$rf_static, a, as_static(b, TM)),
      rf_dynamic = rf_fit(TM$rf_dynamic, a, b),
      rf_svc = rf_fit(TM$svc, a, b)
    )
  })
  gam_p <- tibble(
    taxon = as.character(te$taxon),
    stn = te$StationNme,
    year = te$DataYear,
    gam_static = gam_fit(TM$static, tr, as_static(te, TM)),
    gam_dynamic = gam_fit(TM$dynamic, tr, te, spatial = TRUE)
  )

  out <- tibble(
    taxon = as.character(te$taxon),
    DBOreg = te$DBOreg,
    stn = te$StationNme,
    year = te$DataYear,
    y = te$resp
  ) %>%
    left_join(rf_p, by = c("taxon", "stn", "year")) %>%
    left_join(gam_p, by = c("taxon", "stn", "year"))
  stopifnot(nrow(out) == nrow(te), !anyNA(out))

  list(
    preds = out %>%
      pivot_longer(all_of(MODELS), names_to = "model", values_to = "p") %>%
      mutate(holdout = "Train/test", rung = rung)
  )
}

# Decomposition of a test block --------------------------------------------------

# Splits one vector over one taxon's block into four parts, by sequential projections
# station -> year -> region:year -> residual. The four parts add up to v minus its mean.
#
# Inputs
#   v        a numeric vector, one value per station-year row (observed, predicted, error or
#            SHAP values)
#   stn      the station name of each element of v
#   year     the year of each element of v
#   reg      the region ("1", "2" or "3") of each element of v
# Output
#   a list of four numeric vectors, each the length of v:
#     spatial   the station means, centred on the grand mean
#     global    the year effect after the station means
#     regional  each region's departure from the year effect
#     station   what is left at one station in one year
four_parts <- function(v, stn, year, reg) {
  ry <- paste(reg, year)
  f1 <- fitted(lm(v ~ factor(stn)))
  f2 <- fitted(lm(v ~ factor(stn) + factor(year)))
  f3 <- fitted(lm(v ~ factor(stn) + factor(year) + factor(ry)))
  list(
    spatial = as.numeric(f1 - mean(v)),
    global = as.numeric(f2 - f1),
    regional = as.numeric(f3 - f2),
    station = as.numeric(v - f3)
  )
}

# The six parts of fig3: the regional piece is split by region.
PARTS <- c("ab", "tr_global", "tr_1", "tr_2", "tr_3", "st")

# Picks one of the six parts out of the result of four_parts().
#
# Inputs
#   q        the list returned by four_parts()
#   k        the key of the part, one of PARTS: "ab" (spatial distribution), "tr_global"
#            (global trajectory), "tr_1", "tr_2", "tr_3" (regional trajectory of DBO 1, 2, 3)
#            or "st" (station trajectory)
#   reg      the region ("1", "2" or "3") of each element of the vector q was made from
# Output
#   a numeric vector the length of that vector: the part's value on every row. For tr_1 to
#   tr_3 it is the regional part on that region's rows and zero elsewhere.
part_of <- function(q, k, reg) {
  switch(
    k,
    ab = q$spatial,
    tr_global = q$global,
    tr_1 = q$regional * (reg == "1"),
    tr_2 = q$regional * (reg == "2"),
    tr_3 = q$regional * (reg == "3"),
    st = q$station
  )
}

# Sums of squares of one vector in each of the six parts.
#
# Inputs
#   v        a numeric vector, one value per station-year row (observed values or errors)
#   stn      the station name of each element of v
#   year     the year of each element of v
#   reg      the region ("1", "2" or "3") of each element of v
# Output
#   a numeric vector of six sums of squares, in the order of PARTS
part_ss <- function(v, stn, year, reg) {
  q <- four_parts(v, stn, year, reg)
  map_dbl(PARTS, function(k) sum(part_of(q, k, reg)^2))
}

# Says whether a taxon is scored: its test block must leave >= MIN_RESID_DF residual degrees
# of freedom after the station and region:year effects.
#
# Inputs
#   t        the predictions of one taxon and one model, with columns stn, DBOreg and year
# Output
#   TRUE or FALSE
scored <- function(t) {
  nrow(t) - (n_distinct(t$stn) + n_distinct(paste(t$DBOreg, t$year))) >=
    MIN_RESID_DF
}

# Skill ----------------------------------------------------------------------------

# Skill of every model in each of the six parts, pooled over the scored taxa:
#   skill = 1 - SSE / SS_obs
# SSE is the sum of squares of the error (observed - predicted) in that part and SS_obs that of
# the observations, each summed over the taxa before the ratio is taken.
#
# Inputs
#   preds    the predictions table from fit_response(): one row per test row and model, with
#            columns rung, model, taxon, stn, DBOreg, year, y (observed) and p (predicted)
# Output
#   a tibble with one row per rung, model and part, and columns
#     rung      as in preds
#     model     as in preds
#     part      one of PARTS
#     n_taxa    the number of taxa scored
#     SSE       the error sum of squares in that part, summed over taxa
#     SS_obs    the observed sum of squares in that part, summed over taxa
#     skill     1 - SSE / SS_obs
skill_of <- function(preds) {
  preds %>%
    group_split(rung, model) %>%
    map_dfr(function(x) {
      tx <- keep(group_split(x, taxon), scored)
      ss <- map_dfr(tx, function(t) {
        tibble(
          part = PARTS,
          SSE = part_ss(t$y - t$p, t$stn, t$year, t$DBOreg),
          SS_obs = part_ss(t$y, t$stn, t$year, t$DBOreg)
        )
      })
      ss %>%
        group_by(part) %>%
        summarise(SSE = sum(SSE), SS_obs = sum(SS_obs), .groups = "drop") %>%
        mutate(
          rung = x$rung[1],
          model = x$model[1],
          n_taxa = length(tx),
          skill = 1 - SSE / SS_obs
        ) %>%
        arrange(match(part, PARTS))
    }) %>%
    select(rung, model, part, n_taxa, SSE, SS_obs, skill)
}

# Marks the best model in each cell of fig3: the one with the highest skill in that rung and
# part.
#
# Inputs
#   skill    the skill table from skill_of()
# Output
#   the same table with one more column, best: TRUE for the best model in each rung and part,
#   FALSE for the others
best_per_cell <- function(skill) {
  skill %>%
    group_by(rung, part) %>%
    mutate(best = row_number() == which.max(skill)) %>%
    ungroup()
}

# Bias ------------------------------------------------------------------------------

# Every part is a deviation from a taxon's mean, so the level of the predictions is not in them.
# It is the fifth term of the same split of the squared error, checked for every taxon:
#   SSE_total = n * bias^2 + SSE_spatial + SSE_global + SSE_regional + SSE_station
# with bias = mean(predicted) - mean(observed) on the modelled scale. Pooled over a rung's taxa
# as a ratio of sums, so a rare taxon with a near-zero mean cannot inflate the percentage:
#   pct    = 100 * sum(n * bias) / sum(n * mean observed)
#
# Inputs
#   preds    the predictions table from fit_response(): one row per test row and model, with
#            columns rung, model, taxon, stn, DBOreg, year, y (observed) and p (predicted)
# Output
#   a tibble with one row per rung and model, and columns
#     rung      as in preds
#     model     as in preds
#     bias      mean predicted - mean observed on the modelled scale, pooled over the scored
#               taxa
#     obs       the mean observed value on the modelled scale, pooled likewise
#     pct       the bias in percent of the observed mean, 100 * bias / obs
#     share     the percent of the total squared error carried by the bias
bias_of <- function(preds) {
  preds %>%
    group_split(rung, model) %>%
    map_dfr(function(x) {
      r <- map_dfr(keep(group_split(x, taxon), scored), function(t) {
        e <- t$y - t$p
        n <- length(e)
        s <- map_dbl(four_parts(e, t$stn, t$year, t$DBOreg), function(z) {
          sum(z^2)
        })
        stopifnot(abs(sum(e^2) - (n * mean(e)^2 + sum(s))) < 1e-8)
        tibble(
          n = n,
          bias = mean(t$p) - mean(t$y),
          obs = mean(t$y),
          sse = sum(e^2),
          sse_bias = n * mean(e)^2
        )
      })
      tibble(
        rung = x$rung[1],
        model = x$model[1],
        bias = sum(r$n * r$bias) / sum(r$n),
        obs = sum(r$n * r$obs) / sum(r$n),
        pct = 100 * bias / obs,
        share = 100 * sum(r$sse_bias) / sum(r$sse)
      )
    })
}

# The parts of every row -----------------------------------------------------------------

# The four parts (four_parts()) of the observed and the predicted value on every test row, for
# every model and taxon. Drawn in fig2, which explains the decomposition on one series.
#
# Inputs
#   preds    the predictions table from fit_response(): one row per test row and model, with
#            columns rung, model, taxon, stn, DBOreg, year, y (observed) and p (predicted)
# Output
#   a tibble with one row per test row and model, and columns
#     rung, model, taxon, stn, DBOreg, year, y, p
#               as in preds
#     y_spatial, y_global, y_regional, y_station
#               the four parts of the observed value, computed within each model and taxon
#     p_spatial, p_global, p_regional, p_station
#               the four parts of the predicted value, likewise
parts_of_rows <- function(preds) {
  preds %>%
    group_split(rung, model, taxon) %>%
    map_dfr(function(t) {
      qy <- four_parts(t$y, t$stn, t$year, t$DBOreg)
      qp <- four_parts(t$p, t$stn, t$year, t$DBOreg)
      t %>%
        select(rung, model, taxon, stn, DBOreg, year, y, p) %>%
        mutate(
          y_spatial = qy$spatial,
          y_global = qy$global,
          y_regional = qy$regional,
          y_station = qy$station,
          p_spatial = qp$spatial,
          p_global = qp$global,
          p_regional = qp$regional,
          p_station = qp$station
        )
    })
}

# Trajectories ------------------------------------------------------------------------

# Skill of one plotted trajectory over the test years. Unlike skill_of(), the observed sum of
# squares is taken around the series' own mean.
#
# Inputs
#   o        the observed series, one value per test year
#   p        the predicted series, for the same years
# Output
#   a single number, 1 - sum((o - p)^2) / sum((o - mean(o))^2)
traj_skill <- function(o, p) 1 - sum((o - p)^2) / sum((o - mean(o))^2)

# The observed and predicted trajectories of a single-series response (total biomass, richness),
# for every model, as drawn in fig5. Observed in both blocks, predicted in the test block only.
# Each block is decomposed on its own, as in the skill, so the test-block numbers match it.
#
# Inputs
#   d        the response table, one row per station, year and taxon, with columns
#            StationNme, DataYear, taxon and `col` (a single-series response has one taxon)
#   col      the name of the value column in d (a string: "biomass" or "richness")
#   resp     the function applied to `col` before modelling: fourth for biomass, identity
#            for richness
#   E        the list from setup_env(): env (the environmental table) and TM (the predictor
#            lists)
#   preds    the predictions table from fit_response() for the same response
# Output
#   a tibble with one row per model, panel, view, year and block, and columns
#     model     one of MODELS
#     panel     "Global" (all stations) or "DBO 1", "DBO 2", "DBO 3" (that region's stations)
#     view      "trajectory": the global part for Global, the regional part for a region;
#               "mean": the plain mean of the panel's stations, nothing removed
#     year      the sampling year
#     set       the block, "train" or "test"
#     Observed  the observed series, averaged over the panel's stations
#     Predicted the predicted series, averaged likewise; NA in the training block
#     skill     traj_skill() of the series over the test years, repeated on every row
trajectory_series <- function(d, col, resp, E, preds) {
  tr <- prep_response(d, col, resp, E)$tr
  stopifnot(nlevels(tr$taxon) == 1)
  obs_tr <- tibble(
    stn = tr$StationNme,
    DBOreg = tr$DBOreg,
    year = tr$DataYear,
    y = tr$resp,
    p = NA_real_,
    set = "train"
  )
  map_dfr(unique(preds$model), function(m) {
    te <- preds %>%
      filter(model == m) %>%
      transmute(stn, DBOreg, year, y, p, set = "test")
    rows <- bind_rows(obs_tr, te) %>%
      group_split(set) %>%
      map_dfr(function(b) {
        a <- four_parts(b$y, b$stn, b$year, b$DBOreg)
        f <- if (b$set[1] == "test") {
          four_parts(b$p, b$stn, b$year, b$DBOreg)
        } else {
          list(global = NA_real_, regional = NA_real_)
        }
        mutate(
          b,
          og = a$global,
          pg = f$global,
          orr = a$regional,
          prr = f$regional
        )
      })
    map_dfr(c("Global", "DBO 1", "DBO 2", "DBO 3"), function(pn) {
      r <- if (pn == "Global") {
        mutate(rows, o = og, q = pg)
      } else {
        filter(rows, paste("DBO", DBOreg) == pn) %>% mutate(o = orr, q = prr)
      }
      bind_rows(
        r %>%
          group_by(year, set) %>%
          summarise(
            Observed = mean(o),
            Predicted = mean(q),
            .groups = "drop"
          ) %>%
          mutate(view = "trajectory"),
        r %>%
          group_by(year, set) %>%
          summarise(
            Observed = mean(y),
            Predicted = mean(p),
            .groups = "drop"
          ) %>%
          mutate(view = "mean")
      ) %>%
        mutate(panel = pn)
    }) %>%
      mutate(model = m)
  }) %>%
    group_by(model, panel, view) %>%
    mutate(
      skill = traj_skill(Observed[set == "test"], Predicted[set == "test"])
    ) %>%
    ungroup() %>%
    select(model, panel, view, year, set, Observed, Predicted, skill)
}

# SHAP values of the dynamic forest on the test block --------------------------

# TreeSHAP of rf_dynamic for every test row of a single-series response (total biomass, richness):
# the same forest fit_response() fits (same rows, terms, seed and trees), so p equals the saved
# rf_dynamic prediction. Background = the training rows. Each prediction splits exactly into a
# baseline plus one value per feature, p = base + sum(phi). Drawn as fig6 and figS3.
#
# Inputs
#   d        the response table, one row per station, year and taxon, with columns
#            StationNme, DataYear, taxon and `col` (a single-series response has one taxon)
#   col      the name of the value column in d (a string: "biomass" or "richness")
#   resp     the function applied to `col` before modelling: fourth for biomass, identity
#            for richness
#   E        the list from setup_env(): env (the environmental table) and TM (the predictor
#            lists)
# Output
#   a tibble with one row per test row and predictor, and columns
#     stn       the station name
#     DBOreg    the region ("1", "2" or "3")
#     year      the sampling year
#     y         the observed value, on the modelled scale
#     p         rf_dynamic's prediction, on the modelled scale
#     base      the baseline, the same on every row
#     feature   the predictor's name (Latitude and Longitude separately)
#     phi       its SHAP value on that row
shap_rf_dynamic <- function(d, col, resp, E) {
  terms <- E$TM$rf_dynamic
  tt <- prep_response(d, col, resp, E)
  tr <- tt$tr
  te <- tt$te
  stopifnot(nlevels(tr$taxon) == 1)
  m <- ranger(
    as.formula(paste("resp ~", paste(terms, collapse = " + "))),
    data = tr,
    num.trees = NTREE,
    seed = 1,
    num.threads = 0
  )
  p <- as.numeric(predict(m, data = as.data.frame(te))$predictions)
  sh <- as.matrix(
    treeshap(
      ranger.unify(m, as.data.frame(tr[terms])),
      as.data.frame(te[terms]),
      verbose = FALSE
    )$shaps
  )[, terms, drop = FALSE]
  base <- p - rowSums(sh)
  stopifnot(diff(range(base)) < 1e-8) # one baseline for the whole test block
  as_tibble(sh) %>%
    mutate(
      stn = te$StationNme,
      DBOreg = te$DBOreg,
      year = te$DataYear,
      y = te$resp,
      p = p,
      base = base
    ) %>%
    pivot_longer(all_of(terms), names_to = "feature", values_to = "phi")
}

# SHAP attribution of skill ------------------------------------------------------------

# How each variable moves RF dynamic's skill in each of the six parts, and its bias (fig6,
# figS3). Each test prediction splits exactly into a baseline plus one SHAP value per variable,
# p = base + sum_j phi_j, with latitude and longitude summed into one variable, Position. Every
# part is a linear projection g of the test block (for a region, restricted to its rows), so
# g(p) = sum_j g(phi_j) and the constant baseline drops out. A part's skill then splits exactly
# across variables. A positive contribution moves the predicted part toward
# the observed one, a negative one away.
#
# The bias is a mean, which is linear too, but a mean keeps constants, so the baseline stays in
# as a term of its own (var "Baseline"): the bias the forest would have with every variable at
# its training average. As a percent of the observed mean, the scale of figS1:
#   bias = (base - mean(y)) + sum_j mean(phi_j)
#
# Inputs
#   sh       the SHAP table from shap_rf_dynamic()
#   preds    the predictions table from fit_response() for the same response, used only to
#            check that the SHAP forest's predictions equal the saved rf_dynamic ones
# Output
#   a tibble with one row per part and variable, and columns
#     part      one of PARTS, or "bias"
#     total     the part's skill; for part "bias", the bias in percent of the observed mean
#     var       the variable (Latitude and Longitude summed into Position); part "bias" also
#               has "Baseline"
#     contrib   the variable's share of total; within a part the contributions add up to total
shap_attribution <- function(sh, preds) {
  x <- sh %>%
    mutate(
      var = ifelse(feature %in% c("Latitude", "Longitude"), "Position", feature)
    ) %>%
    group_by(stn, DBOreg, year, y, p, base, var) %>%
    summarise(phi = sum(phi), .groups = "drop") %>%
    pivot_wider(names_from = var, values_from = phi)
  vars <- setdiff(names(x), c("stn", "DBOreg", "year", "y", "p", "base"))
  stopifnot(max(abs(x$base + rowSums(x[vars]) - x$p)) < 1e-8)
  # the SHAP forest is the saved rf_dynamic forest
  m <- inner_join(
    select(x, stn, year, p),
    preds %>% filter(model == "rf_dynamic") %>% select(stn, year, p),
    by = c("stn", "year")
  )
  stopifnot(nrow(m) == nrow(x), max(abs(m$p.x - m$p.y)) < 1e-8)

  q <- map(c(list(y = x$y, p = x$p), as.list(x[vars])), function(v) {
    four_parts(v, x$stn, x$year, x$DBOreg)
  })
  skill <- map_dfr(PARTS, function(k) {
    gy <- part_of(q$y, k, x$DBOreg)
    gp <- part_of(q$p, k, x$DBOreg)
    SS <- sum(gy^2)
    skill <- 1 - sum((gy - gp)^2) / SS
    ck <- map_dbl(vars, function(v) {
      gj <- part_of(q[[v]], k, x$DBOreg)
      (2 * sum(gy * gj) - sum(gj * gp)) / SS
    })
    stopifnot(abs(sum(ck) - skill) < 1e-8)
    tibble(part = k, total = skill, var = vars, contrib = ck)
  })

  ybar <- mean(x$y)
  bias <- tibble(
    part = "bias",
    total = 100 * (mean(x$p) - ybar) / ybar,
    var = c("Baseline", vars),
    contrib = unname(100 * c(x$base[1] - ybar, colMeans(x[vars])) / ybar)
  )
  stopifnot(abs(sum(bias$contrib) - bias$total[1]) < 1e-8)
  bind_rows(skill, bias)
}

# Saving ------------------------------------------------------------------------------

# Saves one result table.
#
# Inputs
#   x        the object to save, usually a tibble
#   name     the response's file name, e.g. "total_biomass"
#   what     the kind of result, e.g. "trajectories"
# Output
#   nothing returned; writes data/<name>_<what>.rds
save_result <- function(x, name, what) {
  saveRDS(x, sprintf("data/%s_%s.rds", name, what))
}

# Saves the three standard tables of one response: its predictions, its skill (with the best
# model per part, from skill_of() and best_per_cell()) and its bias (from bias_of()).
#
# Inputs
#   res      the list returned by fit_response()
#   name     the response's file name, e.g. "total_biomass"
# Output
#   nothing returned; writes data/<name>_preds.rds, data/<name>_skill.rds and
#   data/<name>_bias.rds
save_response <- function(res, name) {
  save_result(res$preds, name, "preds")
  save_result(best_per_cell(skill_of(res$preds)), name, "skill")
  save_result(bias_of(res$preds), name, "bias")
}
