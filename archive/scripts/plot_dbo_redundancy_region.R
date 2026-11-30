# Spatial-redundancy gradient, one panel per DBO region.
#
# Companion to scripts/plot_dbo_redundancy.R, which pools the network. Reads the saved
# predictions from both redundancy fits, so nothing is refitted.
#
# The folds are already within-region — at every rung the k removed stations come from one
# region — so a per-region view is just a matter of scoring each region's own held-out
# stations (RF) and its own within-region pairs (GDM) separately.
#
# THREE COMPONENTS, NOT FOUR. Inside a single region the region:year term collapses onto
# the year term, so the pooled analysis's global and regional trajectories are not
# separable here. The year effect within a region IS that region's whole trajectory, and
# it is labelled just "Trajectory" for that reason — calling it "Regional trajectory"
# would clash with the pooled meaning, where that name denotes the band's DEVIATION from
# the basin-wide signal. Decomposition is station -> year -> residual by sequential
# orthogonal projection, skill pooled across families. Station trajectory is computed
# because the projection needs the residual, and not plotted.
#
# Contiguous design only, matching the main figure.
#
# Output: figures/dbo_redundancy_region.{png,pdf}

suppressMessages(library(tidyverse))

RUNGS <- c("1", "2", "3", "region")
MIN_RESID_DF <- 15
SER <- c("Abundance distribution", "Trajectory", "Community turnover")
COLS <- c("Abundance distribution" = "#DD9100", "Trajectory" = "#1B7837",
          "Community turnover"     = "#254F9A")
XLAB <- c(`1` = "1", `2` = "2", `3` = "3", region = "whole\nregion")

seq3 <- function(v, s, yr) {
  a <- anova(lm(v ~ factor(s) + factor(yr)))[["Sum Sq"]]
  if (length(a) < 3)
    a <- c(a[seq_len(length(a) - 1)], rep(0, 3 - length(a)), a[length(a)])[1:3]
  a
}

# ---- RF: station and year components within each region ---------------------------------
rf <- readRDS("data/rf_dbo_redundancy_preds.rds") %>%
  filter(design == "contiguous") %>%
  group_split(DBOreg, rung) %>%
  map_dfr(function(x) {
    r <- x %>% group_split(taxon) %>% map_dfr(function(t) {
      if (nrow(t) - (n_distinct(t$stn) + n_distinct(t$year)) < MIN_RESID_DF) return(NULL)
      e <- t$y - t$p
      se <- seq3(e, t$stn, t$year); so <- seq3(t$y, t$stn, t$year)
      tibble(e1 = se[1], e2 = se[2], o1 = so[1], o2 = so[2])
    })
    if (!nrow(r)) return(NULL)
    tibble(DBOreg = x$DBOreg[1], rung = x$rung[1], n = nrow(r),
           `Abundance distribution` = 1 - sum(r$e1) / sum(r$o1),
           `Trajectory`             = 1 - sum(r$e2) / sum(r$o2)) %>%
      pivot_longer(c(`Abundance distribution`, `Trajectory`),
                   names_to = "series", values_to = "skill")
  })

# ---- GDM: within-region turnover for each region -----------------------------------------
gd <- readRDS("data/gdm_dbo_redundancy_preds.rds") %>%
  filter(design == "contiguous", !is.na(reg)) %>%
  group_by(DBOreg = reg, rung) %>%
  summarise(series = "Community turnover", n = n(),
            skill = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2), .groups = "drop")

nst <- readRDS("data/data_dbo_zeros.rds") %>% distinct(StationNme, DBOreg) %>% count(DBOreg)
labs <- setNames(sprintf("DBO %s  (%d stations)", nst$DBOreg, nst$n), nst$DBOreg)

d <- bind_rows(rf, gd) %>%
  mutate(series = factor(series, SER), rung = factor(rung, RUNGS),
         region = factor(labs[DBOreg], labs))
stopifnot(!any(is.na(d$series)), !any(is.na(d$rung)), !any(is.na(d$region)))

g <- ggplot(d, aes(rung, skill, colour = series, group = series)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_line(linewidth = 1.1, alpha = 0.7) +
  geom_point(size = 2.8, alpha = 0.7) +
  facet_wrap(~ region, nrow = 1) +
  scale_colour_manual(values = COLS, name = NULL) +
  scale_x_discrete(labels = XLAB) +
  scale_y_continuous(breaks = seq(-2, 1, 0.25), labels = function(x) sprintf("%.2f", x)) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(alpha = 1, linewidth = 1.2))) +
  labs(x = "Stations removed together", y = "Skill  (1 - SSE / SS)",
       title = "Spatial redundancy of the DBO network, by region") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        plot.title = element_text(size = 11),
        legend.position = "bottom", legend.text = element_text(size = 8.5),
        legend.margin = margin(t = 0, b = 0))

ggsave("figures/dbo_redundancy_region.png", g, width = 190, height = 105,
       units = "mm", dpi = 300)
ggsave("figures/dbo_redundancy_region.pdf", g, width = 190, height = 105, units = "mm")
cat("saved -> figures/dbo_redundancy_region.png\n\n")

# the label column is named Region, not region: one of the rung levels IS "region", and
# pivot_wider would then create two columns with the same name
print(as.data.frame(d %>% select(Region = region, series, rung, skill) %>%
        pivot_wider(names_from = rung, values_from = skill) %>%
        arrange(Region, series) %>%
        mutate(across(all_of(RUNGS), ~ round(.x, 3)))), row.names = FALSE)
