library(MASS)
library(ggplot2)
library(dplyr)

set.seed(123)

# ---------------------------------------------------------------------------
# 1. Simulate data: 6 groups whose means fall on a line, but within-group
#    correlation ≈ 0.  Overall (marginal) correlation ≈ 0.7.
# ---------------------------------------------------------------------------

n_per_group <- 20
n_groups    <- 10

# Group means along y ≈ x line with noise (not perfectly straight)
group_centers <- seq(-2, 2, length.out = n_groups)
group_means_x <- group_centers + rnorm(n_groups, 0, 0.4)
group_means_y <- group_centers + rnorm(n_groups, 0, 0.4)

# Within-group covariance: correlation = 0, moderate spread
within_sd  <- 0.5
within_cor <- 0.0
Sigma_within <- matrix(c(within_sd^2,
                          within_cor * within_sd^2,
                          within_cor * within_sd^2,
                          within_sd^2),
                       nrow = 2)

dat_list <- lapply(seq_len(n_groups), function(g) {
  pts <- mvrnorm(n_per_group,
                 mu    = c(group_means_x[g], group_means_y[g]),
                 Sigma = Sigma_within)
  data.frame(x     = pts[, 1],
             y     = pts[, 2],
             group = factor(g))
})

dat <- bind_rows(dat_list)

# Group-level summaries
group_avg <- dat %>%
  group_by(group) %>%
  summarise(x = mean(x), y = mean(y), .groups = "drop")

# Shared palette for groups (Tableau 10)
group_colors <- c("#4E79A7", "#F28E2B", "#76B7B2", "#59A14F", "#EDC948",
                  "#B07AA1", "#FF9DA7", "#9C755F", "#86BCB6", "#E15759")

# Axis labels
x_lab <- "Model Predictions"
y_lab <- "Observations"

# Common theme tweaks
base_theme <- theme_classic(base_size = 13) +
  theme(axis.ticks       = element_blank(),
        axis.text        = element_blank(),
        axis.title       = element_text(size = 25),
        legend.position  = "none")

# Fixed axis range so all three panels share the same space
axis_range <- range(c(dat$x, dat$y)) * 1.05

# ---------------------------------------------------------------------------
# Plot 1 – "Species-wide Predictions"
#   Grey scatter, coloured squares for group means, trend through squares
# ---------------------------------------------------------------------------
p1 <- ggplot() +
  geom_point(data = dat,
             aes(x = x, y = y),
             color = "grey70", alpha = 0.4, size = 5) +
  geom_smooth(data = group_avg,
              aes(x = x, y = y),
              method = "lm", se = FALSE,
              color = "black", linewidth = 1.1,
              linetype = "dashed") +
  geom_point(data = group_avg,
             aes(x = x, y = y, fill = group),
             shape = 22, size = 7, stroke = 0.5, color = "black",
             alpha = 0.9) +
  scale_fill_manual(values = group_colors) +
  coord_cartesian(xlim = axis_range, ylim = axis_range) +
  labs(x = x_lab, y = y_lab) +
  base_theme

# ---------------------------------------------------------------------------
# Plot 2 – "Spatio-temporal Predictions"
#   All points same colour, trend through all data (no group-mean squares)
# ---------------------------------------------------------------------------
p2 <- ggplot() +
  geom_point(data = dat,
             aes(x = x, y = y),
             color = "#8B6914", alpha = 0.7, size = 5) +
  geom_smooth(data = dat,
              aes(x = x, y = y),
              method = "lm", se = FALSE,
              color = "black", linewidth = 1.1,
              linetype = "dashed") +
  coord_cartesian(xlim = axis_range, ylim = axis_range) +
  labs(x = x_lab, y = y_lab) +
  base_theme

# ---------------------------------------------------------------------------
# Plot 3 – "Population-level Forecasts"
#   Points coloured by group, per-group trend lines, squares greyed out
# ---------------------------------------------------------------------------
p3 <- ggplot() +
  geom_point(data = dat,
             aes(x = x, y = y, color = group),
             alpha = 0.3, size = 5) +
  geom_point(data = group_avg,
             aes(x = x, y = y),
             shape = 22, size = 7, stroke = 0.5,
             fill = "grey70", color = "grey50", alpha = 0.7) +
  geom_smooth(data = dat,
              aes(x = x, y = y, group = group, color = group),
              method = "lm", se = FALSE,
              linewidth = 1.5, linetype = "dashed") +
  scale_color_manual(values = group_colors) +
  coord_cartesian(xlim = axis_range, ylim = axis_range) +
  labs(x = x_lab, y = y_lab) +
  base_theme

# ---------------------------------------------------------------------------
# Plot 4 – "Temporal averages"
#   Average across groups (strata) at each time step -> triangles; raw
#   spatio-temporal points greyed out behind; trend through the triangles
#   (same conventions as the species-wide panel, other margin averaged)
# ---------------------------------------------------------------------------
time_avg <- dat %>%
  group_by(group) %>%
  mutate(time = row_number()) %>%
  ungroup() %>%
  group_by(time) %>%
  summarise(x = mean(x), y = mean(y), .groups = "drop")

p4 <- ggplot() +
  geom_point(data = dat,
             aes(x = x, y = y),
             color = "grey70", alpha = 0.4, size = 5) +
  geom_point(data = time_avg,
             aes(x = x, y = y),
             shape = 24, size = 7, stroke = 0.5, color = "black",
             fill = "#2166AC", alpha = 0.9) +
  geom_smooth(data = time_avg,
              aes(x = x, y = y),
              method = "lm", se = FALSE, fullrange = TRUE,
              color = "black", linewidth = 1.8,
              linetype = "dashed") +
  coord_cartesian(xlim = axis_range, ylim = axis_range) +
  labs(x = x_lab, y = y_lab) +
  base_theme

# ---------------------------------------------------------------------------
# Save each plot as JPEG – publication quality, identical dimensions
# ---------------------------------------------------------------------------
w <- 5    # inches
h <- 5
dpi <- 600

ggsave("plot1_species_wide.jpeg",       plot = p1, width = w, height = h,
       dpi = dpi, device = "jpeg")
ggsave("plot2_spatiotemporal.jpeg",      plot = p2, width = w, height = h,
       dpi = dpi, device = "jpeg")
ggsave("plot3_population_level.jpeg",    plot = p3, width = w, height = h,
       dpi = dpi, device = "jpeg")
ggsave("plot4_temporal_average.jpeg",    plot = p4, width = w, height = h,
       dpi = dpi, device = "jpeg")

message("Done – three JPEG files saved in: ", getwd())
