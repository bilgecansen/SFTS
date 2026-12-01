# Walkthrough: splitting prediction error into parts, and the skill of each part
#
# One real case, written out step by step with no loops and no functions of our own, so it can
# be run line by line: TOTAL BIOMASS (fourth root), RF DYNAMIC, the 2013-2019 test block.
# Every number reached here is checked against the tables that script 04 saved, so this is the
# same calculation as functions.R.
#
#   section                              functions.R
#   1  the test block                    (data/total_biomass_preds.rds, written by 04)
#   2  is the taxon scored?              scored()
#   3  the four parts of one vector      four_parts()
#   4  the regional part, band by band   part_of()
#   5  the same parts of the error       four_parts(), part_of()
#   6  sums of squares and skill         part_ss(), skill_of()
#   7  pooling over taxa                 skill_of()
#   8  the best model                    best_per_cell()
#   9  bias, the fifth part              bias_of()
#
# Run from the project root, one line at a time. Nothing is written.

# 1  The test block ------------------------------------------------------------------------------

preds <- readRDS("data/total_biomass_preds.rds")
d <- preds[preds$model == "rf_dynamic", ]
nrow(d) # 111 station-years: 16 stations x 7 years, minus one year missing at SLIP1

y <- d$y # observed, fourth-root total biomass
p <- d$p # predicted by RF dynamic
stn <- d$stn # station
year <- d$year # 2013-2019
reg <- d$DBOreg # band: "1", "2" or "3"
ry <- paste(reg, year) # region-year: one level per band per year, 3 x 7 = 21

table(stn)
table(reg, year) # stations per band per year

# 2  Is the taxon scored? ------------------------------------------------------------------------

# The decomposition fits a station effect and a region-year effect (the year effect sits inside
# region-year, so it costs nothing extra). A taxon is scored only if at least MIN_RESID_DF = 15
# degrees of freedom are left over for the station trajectory. Total biomass passes easily;
# rare families at few stations are what this drops.
n <- length(y)
n_stn <- length(unique(stn))
n_ry <- length(unique(ry))
n - (n_stn + n_ry) # 111 - (16 + 21) = 74
stopifnot(n - (n_stn + n_ry) >= 15)

# 3  The four parts of one vector --------------------------------------------------------------

# Three nested regressions, each adding one effect. The order is fixed: station first, so
# everything that never changes at a station (including the north-south gradient) is the
# abundance distribution; then year; then region-year.

# Step 1: station alone. The fitted value of a one-factor regression is the group mean, so f1
# is each row's station mean.
y_f1 <- fitted(lm(y ~ factor(stn)))
stopifnot(all.equal(unname(y_f1), ave(y, stn))) # ave(): each row's station mean

# Step 2: station + year. What this adds to f1 is the year effect after station means: the
# network-wide year-to-year change.
y_f2 <- fitted(lm(y ~ factor(stn) + factor(year)))

# Step 3: station + year + region-year. What this adds to f2 is each band's departure from the
# network-wide year effect.
y_f3 <- fitted(lm(y ~ factor(stn) + factor(year) + factor(ry)))

# The four parts are the differences between the steps
y_abundance <- y_f1 - mean(y) # station means, centred on the grand mean
y_global <- y_f2 - y_f1 # the year effect: the global trajectory
y_regional <- y_f3 - y_f2 # each band's departure from it: the regional trajectory
y_station <- y - y_f3 # what is left at one station in one year: the station trajectory

# They add back up to y minus its mean, row by row
stopifnot(all.equal(
  unname(y_abundance + y_global + y_regional + y_station),
  y - mean(y)
))

# The global part is (nearly) the same at every station in a year: it is one number per year.
# It is not exactly constant here only because SLIP1 misses a year.
split(round(unname(y_global), 3), year)

# The regional part is (nearly) one number per band per year
split(round(unname(y_regional), 3), ry)

# Each step is a projection onto a bigger set of effects, so the four parts are uncorrelated
# (orthogonal): their cross-products are zero ...
sum(y_abundance * y_global)
sum(y_global * y_regional)
sum(y_regional * y_station)
# ... and therefore their sums of squares add up to the total
sum((y - mean(y))^2)
sum(y_abundance^2) + sum(y_global^2) + sum(y_regional^2) + sum(y_station^2)
stopifnot(all.equal(
  sum((y - mean(y))^2),
  sum(y_abundance^2) + sum(y_global^2) + sum(y_regional^2) + sum(y_station^2)
))

# 4  The regional part, band by band ------------------------------------------------------------

# fig2 shows the regional trajectory separately for each band: keep that band's rows, set the
# others to zero
y_dbo1 <- y_regional * (reg == "1")
y_dbo2 <- y_regional * (reg == "2")
y_dbo3 <- y_regional * (reg == "3")
stopifnot(all.equal(y_dbo1 + y_dbo2 + y_dbo3, y_regional))

# The six parts of fig2 are therefore: abundance, global, DBO 1, DBO 2, DBO 3, station.

# 5  The same parts of the error ---------------------------------------------------------------

# Skill compares each part of the error with the same part of the observations. The error is
# split exactly as y was.
e <- y - p

e_f1 <- fitted(lm(e ~ factor(stn)))
e_f2 <- fitted(lm(e ~ factor(stn) + factor(year)))
e_f3 <- fitted(lm(e ~ factor(stn) + factor(year) + factor(ry)))

e_abundance <- e_f1 - mean(e)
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

# 6  Sums of squares and skill -----------------------------------------------------------------

# For each part: SS_obs is how much there is to predict, SSE how much the model missed.
SS_obs_ab <- sum(y_abundance^2)
SS_obs_global <- sum(y_global^2)
SS_obs_dbo1 <- sum(y_dbo1^2)
SS_obs_dbo2 <- sum(y_dbo2^2)
SS_obs_dbo3 <- sum(y_dbo3^2)
SS_obs_station <- sum(y_station^2)

SSE_ab <- sum(e_abundance^2)
SSE_global <- sum(e_global^2)
SSE_dbo1 <- sum(e_dbo1^2)
SSE_dbo2 <- sum(e_dbo2^2)
SSE_dbo3 <- sum(e_dbo3^2)
SSE_station <- sum(e_station^2)

# skill = 1 - SSE / SS_obs
#   1   the model gets that part exactly right
#   0   no better than predicting nothing for that part (a flat line: SSE = SS_obs)
#   < 0 worse than that: the predicted part moves the wrong way or too much
skill_ab <- 1 - SSE_ab / SS_obs_ab
skill_global <- 1 - SSE_global / SS_obs_global
skill_dbo1 <- 1 - SSE_dbo1 / SS_obs_dbo1
skill_dbo2 <- 1 - SSE_dbo2 / SS_obs_dbo2
skill_dbo3 <- 1 - SSE_dbo3 / SS_obs_dbo3
skill_station <- 1 - SSE_station / SS_obs_station

mine <- c(
  ab = skill_ab,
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
stopifnot(all.equal(unname(mine), saved_rf$skill[match(names(mine), saved_rf$part)]))

# 7  Pooling over taxa -------------------------------------------------------------------------

# Total biomass is one series. Family and class biomass have many taxa, and skill_of() pools
# them by adding up SSE and SS_obs over the scored taxa before dividing:
#   skill = 1 - (SSE_taxon1 + SSE_taxon2 + ...) / (SS_obs_taxon1 + SS_obs_taxon2 + ...)
# So a taxon with more to predict in a part counts more. Here for two families, abundance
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

# 8  The best model ----------------------------------------------------------------------------

# Sections 3-6 with another model's p give that model's skill. The saved table has all five,
# and best marks the highest in each part: the model fig2 draws.
saved[saved$part == "tr_1", c("model", "skill", "best")]
saved$model[saved$part == "tr_1"][which.max(saved$skill[saved$part == "tr_1"])]

# 9  Bias, the fifth part ----------------------------------------------------------------------

# Every part above is centred (each starts from a mean of zero), so none of them sees the level
# of the predictions. The level is what is left: the mean error. With it, the whole squared
# error is accounted for:
#   sum(e^2) = n * mean(e)^2 + SSE_abundance + SSE_global + SSE_regional + SSE_station
SSE_regional <- sum(e_regional^2)
sum(e^2)
n * mean(e)^2 + SSE_ab + SSE_global + SSE_regional + SSE_station
stopifnot(all.equal(
  sum(e^2),
  n * mean(e)^2 + SSE_ab + SSE_global + SSE_regional + SSE_station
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
  unlist(saved_bias[saved_bias$model == "rf_dynamic", c("pct", "share")], use.names = FALSE)
))
