# Space-time equivalence (STE) diagnostic for FLUXNET (US AmeriFlux) monthly GPP.
#
# Mirrors fit_rf_pep725.R / fit_rf_bbs.R. "Taxon" = IGBP vegetation class,
# site = flux tower, response = monthly GPP (identity scale). Per-site temporal
# holdout (last n_test months forecast from the earlier months), three RF model
# types (static / dynamic / decomposed), and the core diagnostic comparing a
# species-wide prediction (across towers) with a population-level forecast
# (month-to-month within a tower). STE holds when the two agree.

library(tidyverse)
library(ranger)
library(foreach)
library(patchwork)
library(ggbeeswarm)

theme_set(theme_bw())

flux <- readRDS("data/data_fluxnet.rds")

drivers <- c("TA_F", "SW_IN_F", "VPD_F", "P_F")

# Filtering / holdout knobs.
min_test_months <- 8 # the held-out final year must have >= this many months
min_train_years <- 5 # tower needs >= this many earlier years to train on
min_sites <- 5 # towers per IGBP class (matches the >4 rule in the other case studies).


# Leave-last-year-out holdout --------------------------------------------
# Hold out each tower's last (reasonably complete) year and forecast all of its
# months from the earlier years.

test_year <- flux %>%
  count(site, year, name = "mo") %>%
  filter(mo >= min_test_months) %>%
  group_by(site) %>%
  summarise(test_year = max(year), .groups = "drop")

flux <- inner_join(flux, test_year, by = "site")
flux_test <- filter(flux, year == test_year)
flux_train <- filter(flux, year < test_year)

# Keep towers with enough training years.
train_ok <- flux_train %>%
  group_by(site) %>%
  summarise(nyr = n_distinct(year), .groups = "drop") %>%
  filter(nyr >= min_train_years)
flux_train <- semi_join(flux_train, train_ok, by = "site")
flux_test <- semi_join(flux_test, train_ok, by = "site")

# Keep IGBP classes with enough towers (in the training set).
veg_n <- flux_train %>%
  group_by(igbp) %>%
  summarise(n = n_distinct(site), .groups = "drop") %>%
  filter(n >= min_sites)
veg <- veg_n$igbp


# Predictor sets ----------------------------------------------------------
# static     = spatial component only
# dynamic    = raw (undecomposed) drivers + 1-month lag
# decomposed = spatial + temporal + residual (drop lag_spatial, ~ redundant)

base_sp <- paste0(drivers, "_spatial")
raw_dyn <- c(drivers, paste0(drivers, "_lag"))
comp_dec <- c(
  paste0(drivers, "_spatial"), paste0(drivers, "_temporal"), paste0(drivers, "_residual"),
  paste0(drivers, "_lag_temporal"), paste0(drivers, "_lag_residual")
)

sel_static <- function(df) df[, c("igbp", "site", "TIMESTAMP", "gpp", "lat", "lon", base_sp)]
sel_dynamic <- function(df) df[, c("igbp", "site", "TIMESTAMP", "gpp", "lat", "lon", raw_dyn)]
sel_decomp <- function(df) df[, c("igbp", "site", "TIMESTAMP", "gpp", "lat", "lon", comp_dec)]
drop_ids <- function(df) select(df, -igbp, -site, -TIMESTAMP)


# Variable-importance diagnostic ------------------------------------------

var_imp <- list()
R2 <- c()
pb <- txtProgressBar(max = length(veg), style = 3)
for (i in seq_along(veg)) {
  d <- sel_decomp(filter(flux_train, igbp == veg[i])) %>% drop_ids()
  res_rf <- ranger(gpp ~ ., data = d, num.trees = 2000, importance = "permutation")
  R2[i] <- res_rf$r.squared
  var_imp[[i]] <- res_rf$variable.importance
  setTxtProgressBar(pb, i)
}
close(pb)

var_imp_sel <- var_imp[which(R2 >= 0.25)]
med_imp <- foreach(i = seq_along(var_imp_sel), .combine = "rbind") %do% {
  z <- var_imp_sel[[i]][order(var_imp_sel[[i]], decreasing = TRUE)]
  data.frame(
    best_imp = c(
      min(str_which(names(z), "spatial")),
      min(str_which(names(z), "temporal")),
      min(str_which(names(z), "residual"))
    ),
    type = c("Spatial", "Temporal", "Residual")
  )
}

g_imp <- ggplot(med_imp) +
  geom_violin(aes(x = type, y = best_imp), linewidth = 1.5, scale = "width") +
  geom_quasirandom(
    aes(x = type, y = best_imp + rnorm(length(best_imp), 0, 0.5), color = type),
    alpha = 0.5, size = 2
  ) +
  scale_color_manual(values = c(
    "Residual" = "#2A3132", "Spatial" = "#763626", "Temporal" = "#90AFC5"
  )) +
  labs(y = "Rank of Top Variable", x = "Variable Composition Type") +
  theme(
    panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
    panel.border = element_blank(),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title = element_text(size = 10)
  )


# Forecast the test months with all three models -------------------------

data_pred <- foreach(i = seq_along(veg)) %do% {
  tr <- filter(flux_train, igbp == veg[i])
  te <- filter(flux_test, igbp == veg[i])

  res_static <- ranger(gpp ~ ., data = drop_ids(sel_static(tr)), num.trees = 2000)
  res_dynamic <- ranger(gpp ~ ., data = drop_ids(sel_dynamic(tr)), num.trees = 2000)
  res_decomp <- ranger(gpp ~ ., data = drop_ids(sel_decomp(tr)), num.trees = 2000)

  sites <- unique(te$site)
  foreach(h = seq_along(sites), .combine = "rbind") %do% {
    te_h <- filter(te, site == sites[h])
    if (nrow(te_h) < min_test_months) return(NULL)

    # static: raw driver values stand in for their spatial components at
    # prediction time (mirrors fit_rf_bbs.R).
    te_static <- te_h[, c("lat", "lon", drivers)]
    names(te_static) <- c("lat", "lon", base_sp)

    y_static <- predict(res_static, data = te_static)$predictions
    y_dynamic <- predict(res_dynamic, data = drop_ids(sel_dynamic(te_h)))$predictions
    y_decomp <- predict(res_decomp, data = drop_ids(sel_decomp(te_h)))$predictions

    data.frame(
      y_pred_sp = y_static, y_pred_sptemp = y_dynamic, y_pred_decomp = y_decomp,
      y = te_h$gpp, species = veg[i], site = sites[h]
    )
  }
}
names(data_pred) <- veg
data_pred <- data_pred[!map_lgl(data_pred, is.null)]


# Example-class observed vs predicted ------------------------------------

best_veg <- names(which.max(map_dbl(data_pred, ~ n_distinct(.x$site))))

plot_pred <- function(v, y_pred) {
  z <- data_pred[[v]]
  ggplot(z) +
    geom_line(
      aes(x = {{ y_pred }}, y = y, group = site),
      linewidth = 1.1, color = "#90AFC5", alpha = 0.7,
      se = FALSE, method = "lm", stat = "smooth"
    ) +
    geom_point(
      data = group_by(z, site) %>% summarise(pred = mean({{ y_pred }}), y = mean(y), .groups = "drop"),
      aes(x = pred, y = y, group = site), color = "#763626", size = 2
    ) +
    labs(title = v, y = "Observed GPP", x = "Predicted GPP") +
    theme(
      legend.position = "none", panel.grid.minor = element_blank(),
      panel.border = element_blank(), axis.title = element_text(size = 10),
      plot.title = element_text(hjust = 0.5)
    )
}

g1 <- plot_pred(best_veg, y_pred_sp)
g2 <- plot_pred(best_veg, y_pred_sptemp)
g3 <- plot_pred(best_veg, y_pred_decomp)


# Core STE diagnostic: species-wide vs population-level ------------------

# Each tower's stable full-record observed mean GPP (the spatial gradient target;
# many years, so it isn't distorted by one held-out year's interannual anomaly).
tower_mean_obs <- flux %>%
  group_by(igbp, site) %>%
  summarise(y_bar = mean(gpp), .groups = "drop")

plot_sp_multi <- function(y_pred) {
  data_pred_all <- do.call(rbind, data_pred)

  # population-level: within-tower month-to-month forecast of the held-out year,
  # median correlation per class (the temporal dimension)
  cor_temp <- data_pred_all %>%
    group_by(species, site) %>%
    summarise(r = cor(y, {{ y_pred }}), .groups = "drop") %>%
    group_by(species) %>%
    summarise(r_med = median(r[!is.na(r)]), .groups = "drop")

  # species-wide: across towers, the tower's full-record observed mean vs its
  # predicted (held-out-year) mean -- the stable spatial gradient
  cor_sp <- data_pred_all %>%
    group_by(species, site) %>%
    summarise(y_pred = mean({{ y_pred }}), .groups = "drop") %>%
    left_join(tower_mean_obs, by = c("species" = "igbp", "site")) %>%
    group_by(species) %>%
    summarise(r = cor(y_bar, y_pred), .groups = "drop")

  dat_cor <- bind_rows(
    transmute(cor_sp, species, r, type = "Species-wide"),
    transmute(cor_temp, species, r = r_med, type = "Population-level")
  )

  ggplot(dat_cor) +
    geom_violin(aes(x = type, y = r), linewidth = 1.5) +
    geom_quasirandom(aes(x = type, y = r, color = type), alpha = 0.6, size = 2) +
    scale_color_manual(values = c("Species-wide" = "#763626", "Population-level" = "#90AFC5")) +
    labs(y = "Prediction Correlation", x = "Prediction Type") +
    theme(
      panel.grid.minor = element_blank(), panel.border = element_blank(),
      axis.title = element_text(size = 10), legend.position = "none"
    ) +
    scale_y_continuous(limits = c(-1.01, 1), breaks = c(-0.6, -0.3, 0, 0.3, 0.6, 0.9))
}

g_pred1 <- plot_sp_multi(y_pred_sp)
g_pred2 <- plot_sp_multi(y_pred_sptemp)
g_pred3 <- plot_sp_multi(y_pred_decomp)


# Component variability ---------------------------------------------------

v <- distinct(flux_train, site, TIMESTAMP, TA_F_spatial, TA_F_temporal, TA_F_residual) %>%
  pivot_longer(cols = c(TA_F_spatial, TA_F_temporal, TA_F_residual))

g4 <- ggplot(v) +
  geom_violin(aes(x = name, y = value), fill = "#485B7C", color = "#792C1F", alpha = 0.5, linewidth = 1.05) +
  labs(x = "Variable Components", y = "Centered Air Temperature") +
  theme(
    panel.grid.minor = element_blank(), panel.border = element_blank(),
    axis.title = element_text(size = 10)
  ) +
  scale_x_discrete(labels = c(
    "TA_F_temporal" = "Temporal", "TA_F_spatial" = "Spatial", "TA_F_residual" = "Residual"
  ))


# Save --------------------------------------------------------------------

plots_fluxnet <- list(
  g1 = g1, g2 = g2, g3 = g3, g4 = g4,
  g_imp = g_imp, g_pred1 = g_pred1, g_pred2 = g_pred2, g_pred3 = g_pred3
)
saveRDS(plots_fluxnet, "figures/plots_fluxnet.rds")

# Numeric summary (decomposed model).
data_pred_all <- do.call(rbind, data_pred)
sw <- data_pred_all %>%
  group_by(species, site) %>%
  summarise(yp = mean(y_pred_decomp), .groups = "drop") %>%
  left_join(tower_mean_obs, by = c("species" = "igbp", "site")) %>%
  group_by(species) %>%
  summarise(species_wide_r = cor(y_bar, yp), .groups = "drop")
pl <- data_pred_all %>%
  group_by(species, site) %>%
  summarise(r = cor(y, y_pred_decomp), .groups = "drop") %>%
  group_by(species) %>%
  summarise(pop_level_r = median(r[!is.na(r)]), n_tower = n(), .groups = "drop")
cat("\n=== STE diagnostic (decomposed model, by IGBP class) ===\n")
print(as.data.frame(left_join(sw, pl, by = "species")), digits = 2)
