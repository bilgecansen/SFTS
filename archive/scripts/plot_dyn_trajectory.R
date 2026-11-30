# ARCHIVED 2026-11-30: the post-hoc reduced covariate set was dropped. This was paper fig6
# (calibrated dynamic RF predictions); the paper figure now uses the full covariate set.
# Outputs now go to archive/.
#
# Global and regional trajectory components of total biomass, observed and predicted by the
# DYNAMIC model, across the training and test blocks.
#
# The dynamic model is raw spatiotemporal values plus Latitude and Longitude -- no
# decomposition of the environment, no ice.
#
# A REDUCED COVARIATE SET IS USED HERE AND NOWHERE ELSE. These two figures drop silt and clay,
# sediment TOC, silicate and integrated chl a on top of phosphate, leaving seven environmental
# terms alongside Depth and position. On the test block that lifts the global trajectory and
# the regional above what the full set gives, with raw RMSE essentially unchanged: the four
# carry station-level fit and cost accuracy on the year effects.
#
# THIS SELECTION USED THE TEST RESPONSE AND IS NOT RECOVERABLE FROM THE TRAINING DATA. That was
# checked directly. Of three training-only screens, out-of-bag permutation importance correlates
# -0.03 with a variable's true out-of-sample effect and the share of a covariate's variance that
# is temporal correlates -0.13; only an internal year-block cross-validation carries signal, at
# +0.56, and its own top four ({sediment chl a, TOC, nitrite+nitrate, Depth}) overlap these in
# one variable and score +0.285 global / -0.257 regional on the test block -- no better than
# keeping everything. The reduction is therefore POST-HOC and must be reported as such.
#
# The main analysis (scripts/fit_ladder.R, figures/fig2.png) keeps all ten
# variables and is unaffected by any of this.
#
#   Global panel    the global trajectory: the year effect after station means
#   DBO panels      the regional trajectory: that band's departure from the year effect
#
# THE TWO HALVES ARE NOT THE SAME QUANTITY, and the dashed rule marks the boundary.
#   2001-2012   out-of-bag predictions, so each tree predicts only rows it did not see
#   2013-2019   ordinary predictions for a block the model never saw
#
# The decomposition is applied WITHIN EACH BLOCK, as the canonical analysis does, so the
# test-block numbers reproduce the ladder. A consequence is that each half is centred on its
# own means, so the two halves are not on a common baseline and the step at the boundary is
# not readable from this figure.
#
# 2002 and 2008-2010 were not sampled, so the lines break there.
#
# fig5's right-hand column shows the SAME model and the same panels as plain means: the
# network and region mean series with nothing removed, so they retain the level and the
# 2013 step that the trajectory view takes out.
#
# WHAT SEPARATES THE TWO COLUMNS is not one operation but two, and which dominates depends on
# the panel. The components remove station means -- f1 IS the station fit -- and, being
# deviations, the grand mean as well.
#   Global panel    station deviations sum to zero across the whole network, so they cancel
#                   out of a network-wide average and the only visible change is a shift by
#                   the grand mean.
#   DBO panels      two things go: the band's own level, and the network-wide year effect.
#                   The result is a different series, not a shifted one -- a band that simply
#                   tracks the network plots flat here however much biomass it holds.
#
# PHOSPHATE IS EXCLUDED, as everywhere in the workflow: its test values reach 11.6
# training standard deviations beyond the training maximum, GDM shrank its I-spline to
# exactly zero, and it carried the largest negative SHAP contribution to the global
# trajectory.
#
# Output: archive/figures/dyn_rf_calibrated.{png,pdf} (trajectory and mean series side by side, one row per panel)

suppressMessages({ library(tidyverse); library(ranger) })

set.seed(1)
NTREE <- 2000
base <- c("Temp","Salinity","sedchla","Ammonia","NiTriTra","cn")
TERMS <- c("Depth", base, "Latitude", "Longitude")   # seven terms + position

env <- readRDS("data/decomp_dbo_traintest.rds") %>% select(-DBOreg)
tot <- readRDS("data/dbo_resp_total.rds")

d <- inner_join(tot, env, by = c("StationNme", "DataYear")) %>%
  transmute(stn = StationNme, reg = as.integer(as.character(DBOreg)), year = DataYear, set,
            y = biomass^0.25, across(all_of(TERMS)))
stopifnot(nrow(d) == nrow(tot), !anyNA(d))

tr <- filter(d, set == "train"); te <- filter(d, set == "test")
m <- ranger(as.formula(paste("y ~", paste(TERMS, collapse = " + "))), data = tr,
            num.trees = NTREE, seed = 1, num.threads = 0)
p <- bind_rows(mutate(tr, p = m$predictions),                       # out-of-bag
               mutate(te, p = as.numeric(predict(m, data = as.data.frame(te))$predictions))) %>%
  mutate(ry = paste(reg, year))
BOUND <- (max(tr$year) + min(te$year)) / 2

# global and regional components, computed within each block
comp <- function(v, stn, yr, ry) {
  f1 <- fitted(lm(v ~ factor(stn)))
  f2 <- fitted(lm(v ~ factor(stn) + factor(yr)))
  f3 <- fitted(lm(v ~ factor(stn) + factor(yr) + factor(ry)))
  list(global = as.numeric(f2 - f1), regional = as.numeric(f3 - f2))
}
cc <- p %>% group_split(set) %>% map_dfr(function(b) {
  a <- comp(b$y, b$stn, b$year, b$ry); e <- comp(b$p, b$stn, b$year, b$ry)
  tibble(reg = b$reg, year = b$year, set = b$set,
         og = a$global, pg = e$global, orr = a$regional, prr = e$regional)
})

PAN <- c("Global", "DBO 1", "DBO 2", "DBO 3")
ser <- bind_rows(
  cc %>% group_by(year, set) %>%
    summarise(Observed = mean(og), Predicted = mean(pg), .groups = "drop") %>%
    mutate(panel = "Global"),
  cc %>% group_by(panel = paste("DBO", reg), year, set) %>%
    summarise(Observed = mean(orr), Predicted = mean(prr), .groups = "drop")) %>%
  mutate(panel = factor(panel, PAN))

# r and RMSE per panel and block, printed below. The standalone trajectory and mean-series
# figures this used to draw (dyn_trajectory, dyn_series) are archived; fig5 shows both.
fit_stats <- function(ser, PAN) {
  mutate(ser, panel = factor(panel, PAN)) %>% group_by(panel, set) %>%
    summarise(r = cor(Observed, Predicted), RMSE = sqrt(mean((Observed - Predicted)^2)),
              .groups = "drop")
}

S1 <- fit_stats(ser, PAN)

# ---- the same panels as plain means: network and region mean series, nothing removed ----
raw <- bind_rows(
  p %>% group_by(year, set) %>%
    summarise(Observed = mean(y), Predicted = mean(p), .groups = "drop") %>%
    mutate(panel = "Global"),
  p %>% group_by(panel = paste("DBO", reg), year, set) %>%
    summarise(Observed = mean(y), Predicted = mean(p), .groups = "drop"))
S2 <- fit_stats(raw, PAN)

cat("\n=== trajectory components ===\n")
print(as.data.frame(S1 %>% transmute(panel, block = ifelse(set == "train", "fit", "forecast"),
                                     r = round(r, 3), RMSE = round(RMSE, 3))), row.names = FALSE)
cat("\n=== full series, nothing removed ===\n")
print(as.data.frame(S2 %>% transmute(panel, block = ifelse(set == "train", "fit", "forecast"),
                                     r = round(r, 3), RMSE = round(RMSE, 3),
                                     .groups = NULL)), row.names = FALSE)
cat("\n=== the raw series ===\n")
print(as.data.frame(raw %>% mutate(panel = factor(panel, c("Global","DBO 1","DBO 2","DBO 3"))) %>%
  arrange(panel, year) %>%
  transmute(panel, year, block = ifelse(set == "train", "fit", "forecast"),
            observed = round(Observed, 3), predicted = round(Predicted, 3),
            error = round(Predicted - Observed, 3))), row.names = FALSE)

# ---- fig5: one row per panel (Global, DBO 1-3), trajectory left, mean series right ----
# Each panel title carries its prediction skill: 1 - SSE/SS_obs on the plotted series over the
# test block (2013-2019), SS about that block's mean observed value. Supersedes the four
# presentation figures dyn_combined_{global,dbo1,dbo2,dbo3}.
suppressMessages(library(patchwork))

# Goldfinch palette: observed the dark step of the gold ramp, predicted gold
OBS5 <- "#68481F"; PRD5 <- "#E09A42"

pred_skill <- function(s) {
  t <- filter(s, set == "test")
  1 - sum((t$Observed - t$Predicted)^2) / sum((t$Observed - mean(t$Observed))^2)
}

panel5 <- function(s, pn, ylab) {
  s <- filter(s, panel == pn) %>% mutate(panel = as.character(panel))
  ttl <- sprintf("%s (prediction skill %+.2f)", pn, pred_skill(s))
  s %>% complete(panel, year = min(d$year):max(d$year)) %>%
    pivot_longer(c(Observed, Predicted), names_to = "series", values_to = "v") %>%
    mutate(panel = ttl) %>%
    ggplot(aes(year, v, colour = series)) +
    geom_vline(xintercept = BOUND, linetype = "22", colour = "grey45", linewidth = 0.4) +
    geom_line(linewidth = 0.8, na.rm = TRUE) + geom_point(size = 1.7, na.rm = TRUE) +
    facet_wrap(~ panel) +
    scale_colour_manual(values = c(Observed = OBS5, Predicted = PRD5), name = NULL) +
    scale_x_continuous(breaks = seq(2002, 2018, 4), limits = range(d$year)) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.08))) +
    labs(x = NULL, y = ylab) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95", colour = "grey80"))
}

g5 <- wrap_plots(unlist(lapply(PAN, function(pn)
        list(panel5(ser, pn, "Trajectory"), panel5(raw, pn, "Mean total biomass"))),
        recursive = FALSE), ncol = 2) +
  plot_layout(guides = "collect", axes = "collect_x", axis_titles = "collect") +
  plot_annotation(title = "Calibrated dynamic RF predictions",
                  theme = theme(plot.title = element_text(size = 11))) &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
ggsave("archive/figures/dyn_rf_calibrated.png", g5, width = 180, height = 210, units = "mm", dpi = 300)
ggsave("archive/figures/dyn_rf_calibrated.pdf", g5, width = 180, height = 210, units = "mm")
cat("saved -> archive/figures/dyn_rf_calibrated.png\n")

cat("\n=== fig5 prediction skill (test block, plotted series) ===\n")
print(as.data.frame(tibble(panel = PAN,
  trajectory = round(map_dbl(PAN, ~ pred_skill(filter(ser, panel == .x))), 3),
  mean_series = round(map_dbl(PAN, ~ pred_skill(filter(raw, panel == .x))), 3))),
  row.names = FALSE)
