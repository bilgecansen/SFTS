# Space-time equivalence (STE) diagnostic for PEP725 phenology.
#
# Mirrors fit_rf_bbs.R: a temporal holdout (train on early years, forecast a
# <=10 year test block), three random-forest model types (static / dynamic /
# decomposed), and the core diagnostic comparing a species-wide prediction
# (across space) against a population-level forecast (year-to-year within a
# station). STE holds when the two agree.
#
# Response is leaf/flower day-of-year (DOY) -- modelled on the identity scale
# (no log, unlike the abundance/biomass case studies).

library(tidyverse)
library(ranger)
library(foreach)
library(patchwork)
library(ggbeeswarm)

theme_set(theme_bw())

pep <- readRDS("data/data_pep725.rds")


# Train / test split ------------------------------------------------------

test_years <- 2010:2019 # last <=10 year block, forecast target
pep_train <- filter(pep, year < min(test_years))
pep_test <- filter(pep, year %in% test_years)

# Keep stations with at least 15 years of observations in the training period,
# then species with at least 5 such stations.
year_n <- pep_train %>%
  group_by(species, site) %>%
  summarise(n = n_distinct(year), .groups = "drop") %>%
  filter(n >= 15)

idx_ss <- paste(year_n$species, year_n$site)
pep_train$species_site <- paste(pep_train$species, pep_train$site)
pep_train2 <- filter(pep_train, species_site %in% idx_ss)

stn_n <- pep_train2 %>%
  group_by(species) %>%
  summarise(n = n_distinct(site), .groups = "drop") %>%
  filter(n > 4)

pep_train3 <- filter(pep_train2, species %in% stn_n$species)
spp <- unique(pep_train3$species) # loop vector; kept distinct from the `species` column


# Predictor sets ----------------------------------------------------------
# static   = spatial component only
# dynamic  = raw (undecomposed) GDD + lag
# decomposed = spatial + temporal + residual (drop lag_spatial, ~ redundant
#              with spatial, mirroring fit_rf_bbs.R)

sel_static <- function(df) {
  select(df, species, site, year, day, lon, lat, alt, gdd_spatial)
}
sel_dynamic <- function(df) {
  select(df, species, site, year, day, lon, lat, alt, gdd, gdd_lag)
}
sel_decomp <- function(df) {
  select(
    df, species, site, year, day, lon, lat, alt,
    contains(c("spatial", "temporal", "residual")), -gdd_lag_spatial
  )
}

# Drop bookkeeping columns before handing a frame to ranger.
drop_ids <- function(df) select(df, -species, -site, -year)


# Variable-importance diagnostic ------------------------------------------
# Rank of the top spatial / temporal / residual variable in the decomposed
# model, per species (mirrors fit_rf_bbs.R).

var_imp <- list()
R2 <- c()
pb <- txtProgressBar(max = length(spp), style = 3)
for (i in seq_along(spp)) {
  d <- sel_decomp(filter(pep_train3, species == spp[i])) %>% drop_ids()
  res_rf <- ranger(
    day ~ .,
    data = d,
    num.trees = 2000,
    importance = "permutation"
  )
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
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.border = element_blank(),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title = element_text(size = 10)
  )


# Forecast the test block with all three models ---------------------------

min_test_obs <- 5 # min test years at a station for a within-station correlation

data_pred <- foreach(i = seq_along(spp)) %do% {
  tr <- filter(pep_train3, species == spp[i])
  te <- filter(pep_test, species == spp[i])

  res_static <- ranger(day ~ ., data = drop_ids(sel_static(tr)), num.trees = 2000)
  res_dynamic <- ranger(day ~ ., data = drop_ids(sel_dynamic(tr)), num.trees = 2000)
  res_decomp <- ranger(day ~ ., data = drop_ids(sel_decomp(tr)), num.trees = 2000)

  sites <- unique(te$site)
  foreach(h = seq_along(sites), .combine = "rbind") %do% {
    te_h <- filter(te, site == sites[h])
    if (nrow(te_h) < min_test_obs) return(NULL)

    # static: the raw GDD stands in for its spatial component at prediction time
    # (mirrors fit_rf_bbs.R, where test bio vars are renamed *_spatial).
    te_static <- sel_dynamic(te_h) %>%
      transmute(lon, lat, alt, gdd_spatial = gdd)

    y_static <- predict(res_static, data = te_static)$predictions
    y_dynamic <- predict(res_dynamic, data = drop_ids(sel_dynamic(te_h)))$predictions
    y_decomp <- predict(res_decomp, data = drop_ids(sel_decomp(te_h)))$predictions

    data.frame(
      y_pred_sp = y_static,
      y_pred_sptemp = y_dynamic,
      y_pred_decomp = y_decomp,
      y = te_h$day,
      species = spp[i],
      site = sites[h]
    )
  }
}
names(data_pred) <- spp
data_pred <- data_pred[!map_lgl(data_pred, is.null)]


# Example-species observed vs predicted -----------------------------------
# Pick the species with the most test stations.
best_sp <- names(which.max(map_dbl(data_pred, ~ n_distinct(.x$site))))

plot_pred <- function(sp, y_pred) {
  z <- data_pred[[sp]]
  ggplot(z) +
    geom_line(
      aes(x = {{ y_pred }}, y = y, group = site),
      linewidth = 1.25, color = "#90AFC5", alpha = 0.8,
      se = FALSE, method = "lm", stat = "smooth"
    ) +
    geom_point(
      data = group_by(z, site) %>%
        summarise(pred = mean({{ y_pred }}), y = mean(y), .groups = "drop"),
      aes(x = pred, y = y, group = site),
      color = "#763626", size = 2
    ) +
    labs(title = sp, y = "Observed DOY", x = "Predicted DOY") +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      axis.title = element_text(size = 10),
      plot.title = element_text(hjust = 0.5)
    )
}

g1 <- plot_pred(best_sp, y_pred_sp)
g2 <- plot_pred(best_sp, y_pred_sptemp)
g3 <- plot_pred(best_sp, y_pred_decomp)


# Core STE diagnostic: species-wide vs population-level -------------------

plot_sp_multi <- function(y_pred) {
  data_pred_all <- do.call(rbind, data_pred)

  # population-level: within-station year-to-year correlation, median per species
  cor_temp <- data_pred_all %>%
    group_by(species, site) %>%
    summarise(r = cor(y, {{ y_pred }}), .groups = "drop") %>%
    group_by(species) %>%
    summarise(r_med = median(r[!is.na(r)]), .groups = "drop")

  # species-wide: correlation of station means across space
  cor_sp <- data_pred_all %>%
    group_by(species, site) %>%
    summarise(y = mean(y), y_pred = mean({{ y_pred }}), .groups = "drop") %>%
    group_by(species) %>%
    summarise(r = cor(y, y_pred), .groups = "drop")

  dat_cor <- data.frame(
    r = c(cor_sp$r, cor_temp$r_med),
    type = rep(c("Species-wide", "Population-level"), each = nrow(cor_sp))
  )

  ggplot(dat_cor) +
    geom_violin(aes(x = type, y = r), linewidth = 1.5) +
    geom_quasirandom(aes(x = type, y = r, color = type), alpha = 0.5, size = 2) +
    scale_color_manual(values = c(
      "Species-wide" = "#763626", "Population-level" = "#90AFC5"
    )) +
    labs(y = "Prediction Correlation", x = "Prediction Type") +
    theme(
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      axis.title = element_text(size = 10),
      legend.position = "none"
    ) +
    scale_y_continuous(limits = c(-1.01, 1), breaks = c(-0.6, -0.3, 0, 0.3, 0.6, 0.9))
}

g_pred1 <- plot_sp_multi(y_pred_sp)
g_pred2 <- plot_sp_multi(y_pred_sptemp)
g_pred3 <- plot_sp_multi(y_pred_decomp)


# Component variability ---------------------------------------------------

v <- distinct(pep_train3, site, year, gdd_spatial, gdd_temporal, gdd_residual) %>%
  pivot_longer(cols = c(gdd_spatial, gdd_temporal, gdd_residual))

g4 <- ggplot(v) +
  geom_violin(
    aes(x = name, y = value),
    fill = "#485B7C", color = "#792C1F", alpha = 0.5, linewidth = 1.05
  ) +
  labs(x = "Variable Components", y = "Centered GDD") +
  theme(
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.title = element_text(size = 10)
  ) +
  scale_x_discrete(labels = c(
    "gdd_temporal" = "Temporal", "gdd_spatial" = "Spatial", "gdd_residual" = "Residual"
  ))


# Save --------------------------------------------------------------------

plots_pep725 <- list(
  g1 = g1, g2 = g2, g3 = g3, g4 = g4,
  g_imp = g_imp,
  g_pred1 = g_pred1, g_pred2 = g_pred2, g_pred3 = g_pred3
)
saveRDS(plots_pep725, "figures/plots_pep725.rds")

# Numeric summary of the diagnostic (per-species, decomposed model).
data_pred_all <- do.call(rbind, data_pred)
sw <- data_pred_all %>%
  group_by(species, site) %>%
  summarise(y = mean(y), yp = mean(y_pred_decomp), .groups = "drop") %>%
  group_by(species) %>%
  summarise(species_wide_r = cor(y, yp), .groups = "drop")
pl <- data_pred_all %>%
  group_by(species, site) %>%
  summarise(r = cor(y, y_pred_decomp), .groups = "drop") %>%
  group_by(species) %>%
  summarise(pop_level_r = median(r[!is.na(r)]), n_stn = n(), .groups = "drop")
cat("\n=== STE diagnostic (decomposed model) ===\n")
print(as.data.frame(left_join(sw, pl, by = "species")), digits = 2)
