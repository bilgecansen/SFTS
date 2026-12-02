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
#                the three temporal components of breakup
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
# breakup enters the svc model only, temporal components only. Between stations the ice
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
# error and of the observations (four_parts), giving the abundance distribution and the global,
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

rd <- function(f) read_csv(file.path("data", f), show_col_types = FALSE)
fourth <- function(b) b^0.25

# Environment ------------------------------------------------------------------

# data/decomp_dbo_traintest.rds (from 01) plus breakup from data/dbo_env.csv, decomposed within
# each block into its three temporal components. Returns the station-year table and the term
# list of every model.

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

setup_env <- function() {
  # breakup; a station with no ice that year already carries its 2000-2019 median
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
      # breakup enters the decomposed model as temporal components only:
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

# static predicts with the year's raw values placed into the _spatial slots
as_static <- function(x, TM) {
  x[TM$sp] <- x[TM$vars]
  x
}

# the two model classes --------------------------------------------------------

# A forest's test-block predictions.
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

clamp <- function(te, tr, terms) {
  for (k in terms) {
    te[[k]] <- pmin(pmax(te[[k]], min(tr[[k]])), max(tr[[k]]))
  }
  te
}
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

# d      the response table: StationNme, DataYear, taxon, and the value column `col`
# resp   the transform of `col` that is modelled
#
# Returns tr and te, with taxon as a factor over the taxa that pass.
# Used by fit_response() and by 07_randomization_test.R, so both see exactly the same rows.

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

# rung   its label in the output tables (family, class, total, richness)
# (d, col, resp as prep_response)
#
# Returns preds: test-block predictions, long over MODELS.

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

# Sequential projections station -> year -> region:year -> residual of one vector over one
# taxon's test block. The four pieces are returned row by row and sum to v minus its mean:
#   abundance   the station means, centred on the grand mean
#   global      the year effect after the station means
#   regional    each region's departure from the year effect
#   station     what is left at one station in one year
four_parts <- function(v, stn, year, reg) {
  ry <- paste(reg, year)
  f1 <- fitted(lm(v ~ factor(stn)))
  f2 <- fitted(lm(v ~ factor(stn) + factor(year)))
  f3 <- fitted(lm(v ~ factor(stn) + factor(year) + factor(ry)))
  list(
    abundance = as.numeric(f1 - mean(v)),
    global = as.numeric(f2 - f1),
    regional = as.numeric(f3 - f2),
    station = as.numeric(v - f3)
  )
}

# The six parts of fig3: the regional piece is split by region.
PARTS <- c("ab", "tr_global", "tr_1", "tr_2", "tr_3", "st")
part_of <- function(q, k, reg) {
  switch(
    k,
    ab = q$abundance,
    tr_global = q$global,
    tr_1 = q$regional * (reg == "1"),
    tr_2 = q$regional * (reg == "2"),
    tr_3 = q$regional * (reg == "3"),
    st = q$station
  )
}

# sum of squares of one vector in each of the six parts
part_ss <- function(v, stn, year, reg) {
  q <- four_parts(v, stn, year, reg)
  map_dbl(PARTS, function(k) sum(part_of(q, k, reg)^2))
}

# A taxon is scored only if its test block leaves >= MIN_RESID_DF residual degrees of freedom
# after the station and region:year effects.
scored <- function(t) {
  nrow(t) - (n_distinct(t$stn) + n_distinct(paste(t$DBOreg, t$year))) >=
    MIN_RESID_DF
}

# Skill ----------------------------------------------------------------------------

# Skill of every model in each of the six parts, pooled over the scored taxa:
#   skill = 1 - SSE / SS_obs
# SSE is the sum of squares of the error (observed - predicted) in that part and SS_obs that of
# the observations. n_taxa is the number of taxa scored.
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

# best = the model with the highest skill in that part (the model drawn in fig3)
best_per_cell <- function(skill) {
  skill %>%
    group_by(rung, part) %>%
    mutate(best = row_number() == which.max(skill)) %>%
    ungroup()
}

# Bias ------------------------------------------------------------------------------

# Every part is a deviation from a taxon's mean, so the level of the predictions is not in them.
# It is the fifth term of the same split of the squared error, checked for every taxon:
#   SSE_total = n * bias^2 + SSE_abundance + SSE_global + SSE_regional + SSE_station
# with bias = mean(predicted) - mean(observed) on the modelled scale. Pooled over a rung's taxa
# as a ratio of sums, so a rare taxon with a near-zero mean cannot inflate the percentage:
#   pct    = 100 * sum(n * bias) / sum(n * mean observed)
#   share  = percent of the total squared error carried by the bias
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
parts_of_rows <- function(preds) {
  preds %>%
    group_split(rung, model, taxon) %>%
    map_dfr(function(t) {
      qy <- four_parts(t$y, t$stn, t$year, t$DBOreg)
      qp <- four_parts(t$p, t$stn, t$year, t$DBOreg)
      t %>%
        select(rung, model, taxon, stn, DBOreg, year, y, p) %>%
        mutate(
          y_abundance = qy$abundance,
          y_global = qy$global,
          y_regional = qy$regional,
          y_station = qy$station,
          p_abundance = qp$abundance,
          p_global = qp$global,
          p_regional = qp$regional,
          p_station = qp$station
        )
    })
}

# Trajectories ------------------------------------------------------------------------

# The observed and predicted trajectories of a single-series response (total biomass, richness),
# for every model, as drawn in fig5. Observed in both blocks, predicted in the test block only.
# Each block is decomposed on its own, as in the skill, so the test-block numbers match it.
#
#   panel  Global (all stations) or DBO 1-3 (that region's stations)
#   view   trajectory: the global piece for Global, the regional piece for a region
#          mean: the plain mean of the panel's stations, nothing removed
#   skill  1 - SSE / SS_obs of the plotted series over the test years
traj_skill <- function(o, p) 1 - sum((o - p)^2) / sum((o - mean(o))^2)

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
          summarise(Observed = mean(o), Predicted = mean(q), .groups = "drop") %>%
          mutate(view = "trajectory"),
        r %>%
          group_by(year, set) %>%
          summarise(Observed = mean(y), Predicted = mean(p), .groups = "drop") %>%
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
# across variables:
#   skill = sum_j [ 2<g(y), g(phi_j)> - <g(phi_j), g(p)> ] / ||g(y)||^2
# A positive contribution moves the predicted part toward the observed one, a negative one away.
#
# The bias is a mean, which is linear too, but a mean keeps constants, so the baseline stays in
# as a term of its own (var "Baseline"): the bias the forest would have with every variable at
# its training average. As a percent of the observed mean, the scale of figS1:
#   bias = (base - mean(y)) + sum_j mean(phi_j)
#
# Returns one row per part and variable: total is the part's skill (for part "bias", the bias
# in percent) and contrib each variable's share of it; the contributions add up to total.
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

# save one result table as data/<name>_<what>.rds
save_result <- function(x, name, what) {
  saveRDS(x, sprintf("data/%s_%s.rds", name, what))
}

# save data/<name>_preds.rds, data/<name>_skill.rds (with the best model per part) and
# data/<name>_bias.rds
save_response <- function(res, name) {
  save_result(res$preds, name, "preds")
  save_result(best_per_cell(skill_of(res$preds)), name, "skill")
  save_result(bias_of(res$preds), name, "bias")
}
