# Space-time equivalence (STE) diagnostic for USA-NPN leaf-out phenology.
#
# US analog to fit_rf_pep725.R. "Taxon" = species, site = NPN site, response =
# leaf-out day-of-year (identity scale). Because NPN series are short, evaluation
# is leave-one-year-out cross-validation (like fit_rf_dbo.R) rather than a
# holdout. Three RF model types (static / dynamic / decomposed) and the core
# diagnostic comparing a species-wide prediction (across sites) with a
# population-level forecast (year-to-year within a site).

library(tidyverse)
library(ranger)
library(foreach)
library(patchwork)
library(ggbeeswarm)

theme_set(theme_bw())

npn <- readRDS("data/data_npn.rds")

min_years <- 5 # site needs >= this many years
min_sites <- 5 # species needs >= this many qualifying sites


# Filter -------------------------------------------------------------------

site_ok <- npn %>%
  group_by(species, site) %>%
  summarise(nyr = n_distinct(year), .groups = "drop") %>%
  filter(nyr >= min_years)

npn2 <- npn %>%
  semi_join(site_ok, by = c("species", "site"))

sp_ok <- npn2 %>%
  group_by(species) %>%
  summarise(n = n_distinct(site), .groups = "drop") %>%
  filter(n >= min_sites)

npn3 <- filter(npn2, species %in% sp_ok$species)
spp <- unique(npn3$species) # loop vector, distinct from the `species` column


# Predictor sets ----------------------------------------------------------

base_sp <- "spring_temp_spatial"
raw_dyn <- c("spring_temp", "spring_temp_lag")
comp_dec <- c(
  "spring_temp_spatial", "spring_temp_temporal", "spring_temp_residual",
  "spring_temp_lag_temporal", "spring_temp_lag_residual"
)

sel_static <- function(df) df[, c("species", "site", "year", "day", "lat", "lon", "elev", base_sp)]
sel_dynamic <- function(df) df[, c("species", "site", "year", "day", "lat", "lon", "elev", raw_dyn)]
sel_decomp <- function(df) df[, c("species", "site", "year", "day", "lat", "lon", "elev", comp_dec)]
drop_ids <- function(df) select(df, -species, -site, -year)


# Variable-importance diagnostic ------------------------------------------

var_imp <- list()
R2 <- c()
pb <- txtProgressBar(max = length(spp), style = 3)
for (i in seq_along(spp)) {
  d <- sel_decomp(filter(npn3, species == spp[i])) %>% drop_ids()
  res_rf <- ranger(day ~ ., data = d, num.trees = 2000, importance = "permutation")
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


# Leave-one-year-out cross-validation -------------------------------------

data_pred <- foreach(i = seq_along(spp)) %do% {
  d_sp <- filter(npn3, species == spp[i])
  years <- sort(unique(d_sp$year))

  foreach(t = seq_along(years), .combine = "rbind") %do% {
    tr <- filter(d_sp, year != years[t])
    te <- filter(d_sp, year == years[t])
    if (nrow(te) < 1) return(NULL)

    res_static <- ranger(day ~ ., data = drop_ids(sel_static(tr)), num.trees = 2000)
    res_dynamic <- ranger(day ~ ., data = drop_ids(sel_dynamic(tr)), num.trees = 2000)
    res_decomp <- ranger(day ~ ., data = drop_ids(sel_decomp(tr)), num.trees = 2000)

    # static: raw spring temp stands in for its spatial component at prediction time
    te_static <- te[, c("lat", "lon", "elev", "spring_temp")]
    names(te_static) <- c("lat", "lon", "elev", base_sp)

    data.frame(
      y_pred_sp = predict(res_static, data = te_static)$predictions,
      y_pred_sptemp = predict(res_dynamic, data = drop_ids(sel_dynamic(te)))$predictions,
      y_pred_decomp = predict(res_decomp, data = drop_ids(sel_decomp(te)))$predictions,
      y = te$day, species = spp[i], site = te$site, year = te$year
    )
  }
}
names(data_pred) <- spp


# Example-species observed vs predicted -----------------------------------

best_sp <- names(which.max(map_dbl(data_pred, ~ n_distinct(.x$site))))

plot_pred <- function(s, y_pred) {
  z <- data_pred[[s]]
  ggplot(z) +
    geom_line(
      aes(x = {{ y_pred }}, y = y, group = site),
      linewidth = 1.1, color = "#90AFC5", alpha = 0.6,
      se = FALSE, method = "lm", stat = "smooth"
    ) +
    geom_point(
      data = group_by(z, site) %>% summarise(pred = mean({{ y_pred }}), y = mean(y), .groups = "drop"),
      aes(x = pred, y = y, group = site), color = "#763626", size = 2
    ) +
    labs(title = s, y = "Observed leaf-out DOY", x = "Predicted DOY") +
    theme(
      legend.position = "none", panel.grid.minor = element_blank(),
      panel.border = element_blank(), axis.title = element_text(size = 10),
      plot.title = element_text(hjust = 0.5)
    )
}

g1 <- plot_pred(best_sp, y_pred_sp)
g2 <- plot_pred(best_sp, y_pred_sptemp)
g3 <- plot_pred(best_sp, y_pred_decomp)


# Core STE diagnostic: species-wide vs population-level ------------------
# LOYO gives out-of-sample predictions for every site-year, so both metrics use
# the full record.

plot_sp_multi <- function(y_pred) {
  data_pred_all <- do.call(rbind, data_pred)

  # population-level: within-site year-to-year correlation, median per species
  cor_temp <- data_pred_all %>%
    group_by(species, site) %>%
    summarise(r = cor(y, {{ y_pred }}), .groups = "drop") %>%
    group_by(species) %>%
    summarise(r_med = median(r[!is.na(r)]), .groups = "drop")

  # species-wide: correlation of site means across space
  cor_sp <- data_pred_all %>%
    group_by(species, site) %>%
    summarise(y = mean(y), y_pred = mean({{ y_pred }}), .groups = "drop") %>%
    group_by(species) %>%
    summarise(r = cor(y, y_pred), .groups = "drop")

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

v <- distinct(npn3, site, year, spring_temp_spatial, spring_temp_temporal, spring_temp_residual) %>%
  pivot_longer(cols = c(spring_temp_spatial, spring_temp_temporal, spring_temp_residual))

g4 <- ggplot(v) +
  geom_violin(aes(x = name, y = value), fill = "#485B7C", color = "#792C1F", alpha = 0.5, linewidth = 1.05) +
  labs(x = "Variable Components", y = "Centered Spring Temperature") +
  theme(
    panel.grid.minor = element_blank(), panel.border = element_blank(),
    axis.title = element_text(size = 10)
  ) +
  scale_x_discrete(labels = c(
    "spring_temp_temporal" = "Temporal", "spring_temp_spatial" = "Spatial",
    "spring_temp_residual" = "Residual"
  ))


# Save --------------------------------------------------------------------

plots_npn <- list(
  g1 = g1, g2 = g2, g3 = g3, g4 = g4,
  g_imp = g_imp, g_pred1 = g_pred1, g_pred2 = g_pred2, g_pred3 = g_pred3
)
saveRDS(plots_npn, "figures/plots_npn.rds")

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
  summarise(pop_level_r = median(r[!is.na(r)]), n_site = n(), .groups = "drop")
cat("\n=== STE diagnostic (decomposed model, by species) ===\n")
print(as.data.frame(left_join(sw, pl, by = "species")), digits = 2)
