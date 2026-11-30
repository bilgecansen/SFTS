# Does refitting every year help? Rolling-origin one-year-ahead forecasts against the fixed
# train/test split, dynamic model, total biomass, trajectory components only.
#
# FIXED     one model fitted on 2001-2012, used to predict all seven test years at once. The
#           canonical setup -- the 2019 forecast is made by a model that is seven years stale.
# ROLLING   predict 2013 from 2001-2012, then ADD THE OBSERVED 2013 DATA and refit, predict
#           2014, add it, and so on to 2019. An expanding window, always one year ahead, so
#           every forecast is made by a model that has seen everything up to the year before.
#
# Both schemes end with a prediction for each of the same 111 test rows, so the components
# are computed on identical rows and only the predictions differ. The comparison is therefore
# clean: it isolates the VALUE OF REFITTING, not a change of target or of scoring.
#
# By construction the first rolling step trains on exactly the fixed training set, so the two
# schemes must agree on 2013 to the last digit. That is asserted rather than assumed.
#
# SCORED on the global and regional trajectory components, as in plot_dyn_trajectory.R:
#   Global   the year effect after station means, network-wide
#   DBO n    that band's departure from the year effect, scored on its own rows
# Components are computed WITHIN the test block, the canonical convention. skill = 1 - SSE/SS
# on the projection; r and RMSE are on the year series of each panel, the quantities the
# figure shows.
#
# Output: figures/dyn_rolling.{png,pdf}, data/dyn_rolling.rds

suppressMessages({ library(tidyverse); library(ranger) })

set.seed(1)
NTREE <- 2000
OBS <- "grey15"; FIX <- "#DD9100"; ROL <- "#254F9A"
base <- c("Temp","Salinity","integchla","sedchla","Ammonia","Phosphate",
          "NiTriTra","Silicate","phigte5","TOC","cn")
TERMS <- c("Depth", base)
FRM <- as.formula(paste("y ~", paste(TERMS, collapse = " + ")))

env <- readRDS("data/decomp_dbo_traintest.rds") %>% select(-DBOreg)
tot <- readRDS("data/dbo_resp_total.rds")
d <- inner_join(tot, env, by = c("StationNme", "DataYear")) %>%
  transmute(stn = StationNme, reg = as.integer(as.character(DBOreg)), year = DataYear, set,
            y = biomass^0.25, across(all_of(TERMS))) %>%
  mutate(ry = paste(reg, year))
stopifnot(nrow(d) == nrow(tot), !anyNA(d))

tr <- filter(d, set == "train"); te <- filter(d, set == "test")
TEST_YRS <- sort(unique(te$year))
cat(sprintf("train %d rows, %d years (%s)\ntest  %d rows, %d years (%s)\n\n",
    nrow(tr), n_distinct(tr$year), paste(sort(unique(tr$year)), collapse = " "),
    nrow(te), length(TEST_YRS), paste(TEST_YRS, collapse = " ")))

fit_pred <- function(train, newdata)
  as.numeric(predict(ranger(FRM, data = train, num.trees = NTREE, seed = 1, num.threads = 0),
                     data = as.data.frame(newdata))$predictions)

# ---- the two schemes ----------------------------------------------------------------------
p_fixed <- fit_pred(tr, te)

roll <- map_dfr(TEST_YRS, function(t) {
  train <- filter(d, year < t)                      # expanding: observed data up to t-1
  new   <- filter(te, year == t)
  tibble(stn = new$stn, year = new$year, p = fit_pred(train, new),
         n_train = nrow(train), n_years = n_distinct(train$year))
})
cat("rolling origin, one year ahead:\n")
print(as.data.frame(roll %>% distinct(year, n_train, n_years) %>%
  transmute(forecast_year = year, train_rows = n_train, train_years = n_years)), row.names = FALSE)

te <- te %>% mutate(p_fixed = p_fixed) %>%
  left_join(roll %>% select(stn, year, p_roll = p), by = c("stn", "year"))
stopifnot(!anyNA(te$p_roll))

# the first rolling fit uses exactly the fixed training set, so 2013 must match exactly
k <- te$year == min(TEST_YRS)
stopifnot(max(abs(te$p_fixed[k] - te$p_roll[k])) < 1e-12)
cat(sprintf("\ncheck: %d rows in %d identical between schemes (same training set)\n\n",
            sum(k), min(TEST_YRS)))

# ---- components, computed within the test block -------------------------------------------
comp <- function(v) {
  f1 <- fitted(lm(v ~ factor(te$stn)))
  f2 <- fitted(lm(v ~ factor(te$stn) + factor(te$year)))
  f3 <- fitted(lm(v ~ factor(te$stn) + factor(te$year) + factor(te$ry)))
  list(global = as.numeric(f2 - f1), regional = as.numeric(f3 - f2))
}
regs <- sort(unique(te$reg))
PAN <- c("Global", paste("DBO", regs))

a <- comp(te$y)
scheme <- function(pv, nm) {
  e <- comp(pv)
  rows <- bind_rows(
    tibble(panel = "Global", keep = list(rep(TRUE, nrow(te))), o = list(a$global),
           pr = list(e$global)),
    map_dfr(regs, ~ tibble(panel = paste("DBO", .x), keep = list(te$reg == .x),
                           o = list(a$regional), pr = list(e$regional))))
  pmap_dfr(rows, function(panel, keep, o, pr) {
    ok <- o[keep]; pk <- pr[keep]
    ser <- tibble(year = te$year[keep], ok, pk) %>% group_by(year) %>%
      summarise(O = mean(ok), P = mean(pk), .groups = "drop")
    tibble(scheme = nm, panel = panel,
           skill = 1 - sum((ok - pk)^2) / sum(ok^2),
           r = cor(ser$O, ser$P), RMSE = sqrt(mean((ser$O - ser$P)^2)))
  })
}
S <- bind_rows(scheme(te$p_fixed, "Fixed"), scheme(te$p_roll, "Rolling")) %>%
  mutate(panel = factor(panel, PAN))

tab <- S %>% pivot_wider(names_from = scheme, values_from = c(skill, r, RMSE)) %>%
  transmute(panel,
            skill_fixed = skill_Fixed, skill_roll = skill_Rolling,
            d_skill = skill_Rolling - skill_Fixed,
            r_fixed = r_Fixed, r_roll = r_Rolling, d_r = r_Rolling - r_Fixed,
            rmse_fixed = RMSE_Fixed, rmse_roll = RMSE_Rolling,
            d_rmse = RMSE_Rolling - RMSE_Fixed)
saveRDS(list(summary = S, table = tab, preds = te %>% select(stn, reg, year, y, p_fixed, p_roll)),
        "data/dyn_rolling.rds")

# ---- figure: the test-block trajectory series under both schemes ---------------------------
ser <- bind_rows(
  tibble(panel = "Global", year = te$year, Observed = a$global,
         Fixed = comp(te$p_fixed)$global, Rolling = comp(te$p_roll)$global),
  map_dfr(regs, function(rr) {
    k <- te$reg == rr
    tibble(panel = paste("DBO", rr), year = te$year[k], Observed = a$regional[k],
           Fixed = comp(te$p_fixed)$regional[k], Rolling = comp(te$p_roll)$regional[k])
  })) %>%
  group_by(panel, year) %>%
  summarise(across(c(Observed, Fixed, Rolling), mean), .groups = "drop") %>%
  mutate(panel = factor(panel, PAN))

lab <- S %>% mutate(t = sprintf("%-8s r %+.2f  RMSE %.3f  skill %+.3f", scheme, r, RMSE, skill)) %>%
  group_by(panel) %>%
  summarise(lab = paste(t[scheme == "Fixed"], t[scheme == "Rolling"], sep = "\n"), .groups = "drop")

g <- ggplot(ser %>% pivot_longer(c(Observed, Fixed, Rolling), names_to = "series", values_to = "v") %>%
              mutate(series = factor(series, c("Observed", "Fixed", "Rolling"))),
            aes(year, v, colour = series)) +
  geom_line(linewidth = 0.85) + geom_point(size = 1.9) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = 0, vjust = 1.25, size = 2.2, colour = "grey25", lineheight = 1.2,
            family = "mono", nudge_x = 0.15) +
  facet_wrap(~ panel, nrow = 2, scales = "free_y") +
  scale_colour_manual(values = c(Observed = OBS, Fixed = FIX, Rolling = ROL), name = NULL) +
  scale_x_continuous(breaks = TEST_YRS) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.30))) +
  labs(x = NULL, y = "Trajectory component, fourth-root biomass",
       title = "Dynamic model, total biomass: fixed train/test against rolling one-year-ahead") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 10),
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        legend.position = "bottom")

ggsave("figures/dyn_rolling.png", g, width = 190, height = 145, units = "mm", dpi = 300)
ggsave("figures/dyn_rolling.pdf", g, width = 190, height = 145, units = "mm")
cat("saved -> figures/dyn_rolling.png\n\n")

cat("=== trajectory components: fixed train/test vs rolling one-year-ahead ===\n")
print(as.data.frame(tab %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)

# ---- why the two disagree ------------------------------------------------------------------
# Rolling wins on the raw predictions and loses on the components, which is not a contradiction.
# The global trajectory IS the year effect after station means, so a bias that is CONSTANT
# across years cancels out of it entirely and only a bias that MOVES between years contributes.
# Refitting each year gives every forecast its own model with its own level, and rolling's bias
# additionally trends as the model absorbs the post-2013 level shift -- a trending bias is
# precisely a spurious year effect. The fixed model is more wrong and more consistently wrong,
# which is the better property for this particular target.
cat("\n=== raw predictions on the same 111 rows ===\n")
print(as.data.frame(tibble(
  scheme = c("Fixed", "Rolling"),
  RMSE = c(sqrt(mean((te$y - te$p_fixed)^2)), sqrt(mean((te$y - te$p_roll)^2))),
  r    = c(cor(te$y, te$p_fixed), cor(te$y, te$p_roll)),
  bias = c(mean(te$p_fixed - te$y), mean(te$p_roll - te$y)),
  bias_sd_across_years = c(sd(tapply(te$p_fixed - te$y, te$year, mean)),
                           sd(tapply(te$p_roll  - te$y, te$year, mean)))) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))), row.names = FALSE)

cat("\n=== yearly means and yearly bias ===\n")
print(as.data.frame(te %>% group_by(year) %>%
  summarise(observed = mean(y), fixed = mean(p_fixed), rolling = mean(p_roll),
            bias_fixed = mean(p_fixed - y), bias_rolling = mean(p_roll - y),
            .groups = "drop") %>%
  mutate(across(-year, ~ round(.x, 3)))), row.names = FALSE)

# ---- second figure: the same series with NO demeaning ---------------------------------------
# The component figure removes each station's mean, which is where the level sits. These are
# the network and region mean series as they are, so the persistent low bias of both schemes
# and rolling's climb toward the observations are visible directly.
RPAN <- c("Network", paste("DBO", regs))
raw <- bind_rows(
  te %>% group_by(year) %>%
    summarise(Observed = mean(y), Fixed = mean(p_fixed), Rolling = mean(p_roll),
              .groups = "drop") %>% mutate(panel = "Network"),
  te %>% group_by(panel = paste("DBO", reg), year) %>%
    summarise(Observed = mean(y), Fixed = mean(p_fixed), Rolling = mean(p_roll),
              .groups = "drop")) %>%
  mutate(panel = factor(panel, RPAN))

Sr <- raw %>% pivot_longer(c(Fixed, Rolling), names_to = "scheme", values_to = "P") %>%
  group_by(panel, scheme) %>%
  summarise(r = cor(Observed, P), RMSE = sqrt(mean((Observed - P)^2)),
            bias = mean(P - Observed), .groups = "drop")
labr <- Sr %>% mutate(t = sprintf("%-8s r %+.2f  RMSE %.3f  bias %+.3f", scheme, r, RMSE, bias)) %>%
  group_by(panel) %>%
  summarise(lab = paste(t[scheme == "Fixed"], t[scheme == "Rolling"], sep = "\n"), .groups = "drop")

g2 <- ggplot(raw %>% pivot_longer(c(Observed, Fixed, Rolling), names_to = "series",
                                  values_to = "v") %>%
               mutate(series = factor(series, c("Observed", "Fixed", "Rolling"))),
             aes(year, v, colour = series)) +
  geom_line(linewidth = 0.85) + geom_point(size = 1.9) +
  geom_text(data = labr, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = 0, vjust = 1.25, size = 2.2, colour = "grey25", lineheight = 1.2,
            family = "mono", nudge_x = 0.15) +
  facet_wrap(~ panel, nrow = 2, scales = "free_y") +
  scale_colour_manual(values = c(Observed = OBS, Fixed = FIX, Rolling = ROL), name = NULL) +
  scale_x_continuous(breaks = TEST_YRS) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.30))) +
  labs(x = NULL, y = "Fourth-root total biomass",
       title = "Dynamic model, total biomass: full series, no demeaning") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 10),
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        legend.position = "bottom")

ggsave("figures/dyn_rolling_series.png", g2, width = 190, height = 145, units = "mm", dpi = 300)
ggsave("figures/dyn_rolling_series.pdf", g2, width = 190, height = 145, units = "mm")
cat("\nsaved -> figures/dyn_rolling_series.png\n")

cat("\n=== full series, no demeaning ===\n")
print(as.data.frame(Sr %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
cat("\n")
print(as.data.frame(raw %>% arrange(panel, year) %>%
  mutate(across(c(Observed, Fixed, Rolling), ~ round(.x, 3)))), row.names = FALSE)
