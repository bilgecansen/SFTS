# Walkthrough: splitting prediction error into parts, the skill of each part, and how SHAP
# splits that skill across the variables
#
# One real case, written out step by step with no loops and no functions of our own, so it can
# be run line by line: TOTAL BIOMASS (fourth root), RF DYNAMIC, the 2013-2019 test block.
# Every number reached here is checked against the tables that script 04 saved, so this is the
# same calculation as functions.R.
#
#   section                                  functions.R
#   1  the test block                        (data/total_biomass_preds.rds, written by 04)
#   2  is the taxon scored?                  scored()
#   3  the four parts of one vector          four_parts()
#   4  the regional part, region by region   part_of()
#   5  the same parts of the error           four_parts(), part_of()
#   6  sums of squares and skill             part_ss(), skill_of()
#   7  pooling over taxa                     skill_of()
#   8  the best model                        best_per_cell()
#   9  bias, the fifth part                  bias_of()
#
#   SHAP (fig6, figS3)
#   10 where the SHAP values come from       shap_rf_dynamic()
#   11 baseline + SHAP values = prediction   shap_rf_dynamic()
#   12 latitude and longitude as one         shap_attribution()
#   13 every column split into parts         shap_attribution()
#   14 one part's skill, split by variable   shap_attribution()
#   15 all six parts                         shap_attribution()
#   16 bias, split by variable               shap_attribution()
#
# Run from the project root, one line at a time. Nothing is written.

# 1  The test block ------------------------------------------------------------

preds <- readRDS("data/total_biomass_preds.rds")
d <- preds[preds$model == "rf_dynamic", ]
nrow(d) # 111 station-years: 16 stations x 7 years, minus one year missing at SLIP1

y <- d$y # observed, fourth-root total biomass
p <- d$p # predicted by RF dynamic
stn <- d$stn # station
year <- d$year # 2013-2019
reg <- d$DBOreg # region: "1", "2" or "3"
ry <- paste(reg, year) # region-year: one level per region per year, 3 x 7 = 21

table(stn)
table(reg, year) # stations per region per year

# 2  Is the taxon scored? ------------------------------------------------------

# The decomposition fits a station effect and a region-year effect (the year effect sits inside
# region-year, so it costs nothing extra). A taxon is scored only if at least MIN_RESID_DF = 15
# degrees of freedom are left over for the station trajectory. Total biomass passes easily;
# rare families at few stations are what this drops.
n <- length(y)
n_stn <- length(unique(stn))
n_ry <- length(unique(ry))
n - (n_stn + n_ry) # 111 - (16 + 21) = 74
stopifnot(n - (n_stn + n_ry) >= 15)

# 3  The four parts of one vector ----------------------------------------------

# Three nested regressions, each adding one effect. The order is fixed: station first, so
# everything that never changes at a station (including the north-south gradient) is the
# spatial distribution; then year; then region-year.

# Step 1: station alone. The fitted value of a one-factor regression is the group mean, so f1
# is each row's station mean.
y_f1 <- fitted(lm(y ~ factor(stn)))
stopifnot(all.equal(unname(y_f1), ave(y, stn))) # ave(): each row's station mean

# Step 2: station + year. What this adds to f1 is the year effect after station means: the
# network-wide year-to-year change.
y_f2 <- fitted(lm(y ~ factor(stn) + factor(year)))

# Step 3: station + year + region-year. What this adds to f2 is each region's departure from the
# network-wide year effect.
y_f3 <- fitted(lm(y ~ factor(stn) + factor(year) + factor(ry)))

# The four parts are the differences between the steps
y_spatial <- y_f1 - mean(y) # station means, centred on the grand mean
y_global <- y_f2 - y_f1 # the year effect: the global trajectory
y_regional <- y_f3 - y_f2 # each region's departure from it: the regional trajectory
y_station <- y - y_f3 # what is left at one station in one year: the station trajectory

# They add back up to y minus its mean, row by row
stopifnot(all.equal(
  unname(y_spatial + y_global + y_regional + y_station),
  y - mean(y)
))

# The global part is (nearly) the same at every station in a year: it is one number per year.
# It is not exactly constant here only because SLIP1 misses a year.
split(round(unname(y_global), 3), year)

# The regional part is (nearly) one number per region per year
split(round(unname(y_regional), 3), ry)

# Each step is a projection onto a bigger set of effects, so the four parts are uncorrelated
# (orthogonal): their cross-products are zero ...
sum(y_spatial * y_global)
sum(y_global * y_regional)
sum(y_regional * y_station)
# ... and therefore their sums of squares add up to the total
sum((y - mean(y))^2)
sum(y_spatial^2) + sum(y_global^2) + sum(y_regional^2) + sum(y_station^2)
stopifnot(all.equal(
  sum((y - mean(y))^2),
  sum(y_spatial^2) + sum(y_global^2) + sum(y_regional^2) + sum(y_station^2)
))

# 4  The regional part, region by region ---------------------------------------

# fig3 shows the regional trajectory separately for each region: keep that region's rows, set the
# others to zero
y_dbo1 <- y_regional * (reg == "1")
y_dbo2 <- y_regional * (reg == "2")
y_dbo3 <- y_regional * (reg == "3")
stopifnot(all.equal(y_dbo1 + y_dbo2 + y_dbo3, y_regional))

# So the six parts of fig3 are: spatial distribution, global, DBO 1, DBO 2, DBO 3, station.

# 5  The same parts of the error -----------------------------------------------

# Skill compares each part of the error with the same part of the observations. The error is
# split exactly as y was.
e <- y - p

e_f1 <- fitted(lm(e ~ factor(stn)))
e_f2 <- fitted(lm(e ~ factor(stn) + factor(year)))
e_f3 <- fitted(lm(e ~ factor(stn) + factor(year) + factor(ry)))

e_spatial <- e_f1 - mean(e)
e_global <- e_f2 - e_f1
e_regional <- e_f3 - e_f2
e_station <- e - e_f3

e_dbo1 <- e_regional * (reg == "1")
e_dbo2 <- e_regional * (reg == "2")
e_dbo3 <- e_regional * (reg == "3")

# The split is linear: the parts of the error are the parts of y minus the parts of p. So
# e_global is the observed global trajectory minus the predicted one, and so on. (This is also
# what lets the SHAP attribution split skill by variable.)
p_f1 <- fitted(lm(p ~ factor(stn)))
p_f2 <- fitted(lm(p ~ factor(stn) + factor(year)))
p_global <- p_f2 - p_f1
stopifnot(all.equal(unname(e_global), unname(y_global - p_global)))

# 6  Sums of squares and skill -------------------------------------------------

# For each part: SS_obs is how much there is to predict, SSE how much the model missed.
SS_obs_spatial <- sum(y_spatial^2)
SS_obs_global <- sum(y_global^2)
SS_obs_dbo1 <- sum(y_dbo1^2)
SS_obs_dbo2 <- sum(y_dbo2^2)
SS_obs_dbo3 <- sum(y_dbo3^2)
SS_obs_station <- sum(y_station^2)

SSE_spatial <- sum(e_spatial^2)
SSE_global <- sum(e_global^2)
SSE_dbo1 <- sum(e_dbo1^2)
SSE_dbo2 <- sum(e_dbo2^2)
SSE_dbo3 <- sum(e_dbo3^2)
SSE_station <- sum(e_station^2)

# skill = 1 - SSE / SS_obs
#   1   the model gets that part exactly right
#   0   no better than predicting nothing for that part (a flat line: SSE = SS_obs)
#   < 0 worse than that: the predicted part moves the wrong way or too much
skill_spatial <- 1 - SSE_spatial / SS_obs_spatial
skill_global <- 1 - SSE_global / SS_obs_global
skill_dbo1 <- 1 - SSE_dbo1 / SS_obs_dbo1
skill_dbo2 <- 1 - SSE_dbo2 / SS_obs_dbo2
skill_dbo3 <- 1 - SSE_dbo3 / SS_obs_dbo3
skill_station <- 1 - SSE_station / SS_obs_station

# Named with the keys the saved tables use: "ab" is the spatial distribution
mine <- c(
  ab = skill_spatial,
  tr_global = skill_global,
  tr_1 = skill_dbo1,
  tr_2 = skill_dbo2,
  tr_3 = skill_dbo3,
  st = skill_station
)
mine

# The same six numbers, as saved by 04
saved <- readRDS("data/total_biomass_skill.rds")
saved_rf <- saved[saved$model == "rf_dynamic", ]
saved_rf
stopifnot(all.equal(
  unname(mine),
  saved_rf$skill[match(names(mine), saved_rf$part)]
))

# 7  Pooling over taxa ---------------------------------------------------------

# Total biomass is one series. Family and class biomass have many taxa, and skill_of() pools
# them by adding up SSE and SS_obs over the scored taxa before dividing:
#   skill = 1 - (SSE_taxon1 + SSE_taxon2 + ...) / (SS_obs_taxon1 + SS_obs_taxon2 + ...)
# So a taxon with more to predict in a part counts more. Here for two families, spatial
# part only, RF dynamic: Maldanidae (16 stations) and Ophiuridae (6 stations).
fam <- readRDS("data/family_biomass_preds.rds")
a <- fam[fam$model == "rf_dynamic" & fam$taxon == "MALDANIDAE", ]
b <- fam[fam$model == "rf_dynamic" & fam$taxon == "OPHIURIDAE", ]

a_e <- a$y - a$p
a_SS_obs <- sum((fitted(lm(a$y ~ factor(a$stn))) - mean(a$y))^2)
a_SSE <- sum((fitted(lm(a_e ~ factor(a$stn))) - mean(a_e))^2)

b_e <- b$y - b$p
b_SS_obs <- sum((fitted(lm(b$y ~ factor(b$stn))) - mean(b$y))^2)
b_SSE <- sum((fitted(lm(b_e ~ factor(b$stn))) - mean(b_e))^2)

1 - a_SSE / a_SS_obs # Maldanidae alone
1 - b_SSE / b_SS_obs # Ophiuridae alone
1 - (a_SSE + b_SSE) / (a_SS_obs + b_SS_obs) # pooled: not the average of the two

# 8  The best model ------------------------------------------------------------

# Sections 3-6 with another model's p give that model's skill. The saved table has all five,
# and best marks the highest in each part: the model fig3 draws.
saved[saved$part == "tr_1", c("model", "skill", "best")]
saved$model[saved$part == "tr_1"][which.max(saved$skill[saved$part == "tr_1"])]

# 9  Bias, the fifth part ------------------------------------------------------

# Every part above is centred (each starts from a mean of zero), so none of them sees the level
# of the predictions. The level is what is left: the mean error. With it, the whole squared
# error is accounted for:
#   sum(e^2) = n * mean(e)^2 + SSE_spatial + SSE_global + SSE_regional + SSE_station
SSE_regional <- sum(e_regional^2)
sum(e^2)
n * mean(e)^2 + SSE_spatial + SSE_global + SSE_regional + SSE_station
stopifnot(all.equal(
  sum(e^2),
  n * mean(e)^2 + SSE_spatial + SSE_global + SSE_regional + SSE_station
))

# bias = mean predicted - mean observed (negative: the model predicts too little)
bias <- mean(p) - mean(y)
pct <- 100 * bias / mean(y) # as a percent of the observed mean: figS1
share <- 100 * n * mean(e)^2 / sum(e^2) # percent of the squared error the bias carries
c(bias = bias, pct = pct, share = share)

saved_bias <- readRDS("data/total_biomass_bias.rds")
saved_bias[saved_bias$model == "rf_dynamic", ]
stopifnot(all.equal(
  c(pct, share),
  unlist(
    saved_bias[saved_bias$model == "rf_dynamic", c("pct", "share")],
    use.names = FALSE
  )
))

# 10 Where the SHAP values come from -------------------------------------------

# SHAP explains each prediction of the forest by splitting it into one contribution per
# variable. The forest is the one 04 fits: RF dynamic, trained on 2000-2012, predicting
# 2013-2019. To see where the SHAP values come from, it is refitted here from the same data, in
# the same row order, with the same settings, and checked against the saved predictions.
library(ranger)
library(treeshap)

# The response: fourth-root total biomass, every station-year
cls <- readr::read_csv("data/dbo_class.csv", show_col_types = FALSE)
tot <- cls[cls$class == "Total", ]

# The environment, as 01 wrote it (raw values, centred on the training mean)
env <- readRDS("data/decomp_dbo_traintest.rds")
i <- match(
  paste(tot$StationNme, tot$DataYear),
  paste(env$StationNme, env$DataYear)
)

# RF dynamic's variables: depth, the 10 in-situ variables as measured that year, and position
terms <- c(
  "Depth",
  "Temp",
  "Salinity",
  "integchla",
  "sedchla",
  "Ammonia",
  "NiTriTra",
  "Silicate",
  "phigte5",
  "TOC",
  "cn",
  "Latitude",
  "Longitude"
)
dat <- data.frame(
  stn = tot$StationNme,
  year = tot$DataYear,
  set = env$set[i],
  resp = tot$biomass^0.25,
  env[i, terms]
)
tr <- dat[dat$set == "train", ] # 131 station-years, 2000-2012
te <- dat[dat$set == "test", ] # 111 station-years, 2013-2019
# te holds the same rows, in the same order, as section 1
stopifnot(identical(paste(te$stn, te$year), paste(stn, year)))

forest <- ranger(
  resp ~ Depth +
    Temp +
    Salinity +
    integchla +
    sedchla +
    Ammonia +
    NiTriTra +
    Silicate +
    phigte5 +
    TOC +
    cn +
    Latitude +
    Longitude,
  data = tr,
  num.trees = 2000,
  seed = 1
)
p_forest <- predict(forest, data = te)$predictions
stopifnot(all.equal(p_forest, p)) # the saved RF dynamic predictions

# TreeSHAP. The training rows are the background: a variable's SHAP value is how much knowing
# its actual value moves the prediction away from what the forest would predict on average over
# the training rows, averaged over every order in which the variables could be revealed.
# treeshap computes this exactly from the trees.
shap <- treeshap(ranger.unify(forest, tr[terms]), te[terms], verbose = FALSE)
# one row per test station-year, one column per variable
Phi <- as.matrix(shap$shaps)[, terms]
rownames(Phi) <- NULL # row numbers carried over from te, not needed
dim(Phi) # 111 x 13
round(head(Phi, 3), 3)

# 11 Baseline + SHAP values = prediction ---------------------------------------

# For every row, the prediction is a baseline plus that row's SHAP values. What is left after
# taking the SHAP values away is the same number in every row: the baseline.
base_rows <- p - rowSums(Phi)
range(base_rows) # one number
base <- base_rows[1]

# The baseline is the forest's average prediction over the training rows (the background), which
# is almost exactly the training mean of fourth-root total biomass
mean(predict(forest, data = tr)$predictions)
mean(tr$resp)
stopifnot(all.equal(base, mean(predict(forest, data = tr)$predictions)))

# One row written out: SLIP1 in 2013
Phi[1, ]
base + sum(Phi[1, ])
p[1]

# The same SHAP values, as saved by 04 (one row per station-year and variable)
saved_shap <- readRDS("data/total_biomass_shap_rf_dynamic.rds")
Phi_saved <- matrix(saved_shap$phi, ncol = 13, byrow = TRUE)
stopifnot(all.equal(unname(Phi), Phi_saved))

# 12 Latitude and longitude as one variable ------------------------------------

# Position is one thing, so its two coordinates are added into one column. SHAP values add, so
# nothing is lost: the prediction is still the baseline plus the row sum.
Phi12 <- cbind(
  Phi[, c(
    "Depth",
    "Temp",
    "Salinity",
    "integchla",
    "sedchla",
    "Ammonia",
    "NiTriTra",
    "Silicate",
    "phigte5",
    "TOC",
    "cn"
  )],
  Position = Phi[, "Latitude"] + Phi[, "Longitude"]
)
vars <- colnames(Phi12)
stopifnot(all.equal(base + rowSums(Phi12), p))

# 13 Every column split into parts ---------------------------------------------

# The decomposition of section 3 is applied to y, p and every SHAP column. lm() with a matrix on
# the left fits each column separately, so one call does all 14 columns at once.
M <- cbind(y = y, p = p, Phi12)
M_f1 <- fitted(lm(M ~ factor(stn)))
M_f2 <- fitted(lm(M ~ factor(stn) + factor(year)))
M_f3 <- fitted(lm(M ~ factor(stn) + factor(year) + factor(ry)))

M_mean <- matrix(colMeans(M), nrow = n, ncol = ncol(M), byrow = TRUE)
M_spatial <- M_f1 - M_mean # spatial distribution
M_gl <- M_f2 - M_f1 # global trajectory
M_rg <- M_f3 - M_f2 # regional trajectory
M_st <- M - M_f3 # station trajectory

# The y column is the same as in section 3
stopifnot(all.equal(unname(M_gl[, "y"]), unname(y_global)))

# A constant has no parts: every step of the decomposition removes it. So the baseline drops
# out, and each part of the prediction is the sum of the same part of the SHAP columns.
fitted(lm(rep(base, n) ~ factor(stn))) - base # all zero
stopifnot(all.equal(M_gl[, "p"], rowSums(M_gl[, vars])))

# 14 One part's skill, split by variable: the global trajectory ----------------

gy <- M_gl[, "y"] # the observed global trajectory
gp <- M_gl[, "p"] # the predicted one
G <- M_gl[, vars] # each variable's piece of the predicted one (rowSums(G) = gp)

# The skill of section 6
SS <- sum(gy^2)
1 - sum((gy - gp)^2) / SS
stopifnot(all.equal(1 - sum((gy - gp)^2) / SS, skill_global))

# Expand the square: sum((gy - gp)^2) = SS - 2 * sum(gy * gp) + sum(gp^2), so
#   skill = (2 * sum(gy * gp) - sum(gp^2)) / SS
(2 * sum(gy * gp) - sum(gp^2)) / SS

# gp is the sum of the variables' pieces, so both sums split by variable:
#   sum(gy * gp) = sum over variables of sum(gy * G_j)
#   sum(gp^2)    = sum over variables of sum(G_j * gp)
# and each variable's share of the skill is
#   contribution_j = (2 * sum(gy * G_j) - sum(G_j * gp)) / SS
contrib_gl <- (2 * colSums(gy * G) - colSums(G * gp)) / SS
round(sort(contrib_gl), 3)
sum(contrib_gl)
stopifnot(all.equal(sum(contrib_gl), skill_global))

# Reading the two terms, for one variable (salinity):
#   2 * sum(gy * G_j) / SS   credit: how far the variable moves the predicted trajectory in the
#                            direction the observed one went
#   sum(G_j * gp) / SS       cost: the variable's share of the predicted trajectory's size,
#                            which counts against the skill whether or not it was right
# A variable that moves the prediction without following the observed trajectory earns no
# credit and still pays the cost, so its contribution is negative.
2 * sum(gy * G[, "Salinity"]) / SS
sum(G[, "Salinity"] * gp) / SS
contrib_gl[["Salinity"]]

# 15 All six parts -------------------------------------------------------------

# The same two lines for every part. For a region, only that region's rows are kept, as in
# section 4.
M_dbo1 <- M_rg * (reg == "1")
M_dbo2 <- M_rg * (reg == "2")
M_dbo3 <- M_rg * (reg == "3")

contrib_spatial <- (2 *
  colSums(M_spatial[, "y"] * M_spatial[, vars]) -
  colSums(M_spatial[, vars] * M_spatial[, "p"])) /
  sum(M_spatial[, "y"]^2)
contrib_dbo1 <- (2 *
  colSums(M_dbo1[, "y"] * M_dbo1[, vars]) -
  colSums(M_dbo1[, vars] * M_dbo1[, "p"])) /
  sum(M_dbo1[, "y"]^2)
contrib_dbo2 <- (2 *
  colSums(M_dbo2[, "y"] * M_dbo2[, vars]) -
  colSums(M_dbo2[, vars] * M_dbo2[, "p"])) /
  sum(M_dbo2[, "y"]^2)
contrib_dbo3 <- (2 *
  colSums(M_dbo3[, "y"] * M_dbo3[, vars]) -
  colSums(M_dbo3[, vars] * M_dbo3[, "p"])) /
  sum(M_dbo3[, "y"]^2)
contrib_st <- (2 *
  colSums(M_st[, "y"] * M_st[, vars]) -
  colSums(M_st[, vars] * M_st[, "p"])) /
  sum(M_st[, "y"]^2)

# Each part's contributions add up to that part's skill (section 6)
c(sum(contrib_spatial), skill_spatial)
c(sum(contrib_dbo1), skill_dbo1)
c(sum(contrib_dbo2), skill_dbo2)
c(sum(contrib_dbo3), skill_dbo3)
c(sum(contrib_st), skill_station)

# One table, as fig6 draws it: a row per variable, a column per part
attribution <- cbind(
  ab = contrib_spatial,
  tr_global = contrib_gl,
  tr_1 = contrib_dbo1,
  tr_2 = contrib_dbo2,
  tr_3 = contrib_dbo3,
  st = contrib_st
)
round(attribution, 3)

# The same numbers, as saved by 04
saved_att <- readRDS("data/total_biomass_shap_attribution.rds")
stopifnot(all.equal(
  as.vector(attribution),
  saved_att$contrib[match(
    paste(rep(colnames(attribution), each = length(vars)), vars),
    paste(saved_att$part, saved_att$var)
  )]
))

# 16 Bias, split by variable ---------------------------------------------------

# The bias panel of fig6. The bias is a mean, and a mean is linear too, so it splits the same
# way. Here the baseline does not drop out (a mean keeps constants), so it is a term of its own:
#   bias = mean(p) - mean(y) = (base - mean(y)) + sum over variables of mean(SHAP_j)
# base - mean(y) is the bias the forest would have if every variable sat at its training
# average: the training level against the observed test level.
base - mean(y) # the baseline gap
colMeans(Phi12) # each variable's push on the mean prediction
bias
stopifnot(all.equal(bias, (base - mean(y)) + sum(colMeans(Phi12))))

# As a percent of the observed mean, the scale of figS1
bias_split <- 100 * c(Baseline = base - mean(y), colMeans(Phi12)) / mean(y)
round(bias_split, 2)

# The same numbers, as saved by 04
saved_bias_split <- saved_att[saved_att$part == "bias", ]
stopifnot(all.equal(
  unname(bias_split),
  saved_bias_split$contrib[match(names(bias_split), saved_bias_split$var)]
))
