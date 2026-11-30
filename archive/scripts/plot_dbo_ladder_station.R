# Ladder figure, STATION TRAJECTORY only, split by region.
#
# Fourth of the per-component set, alongside plot_dbo_ladder_spatial.R (abundance
# distribution), plot_dbo_ladder_regional.R (regional trajectory) and
# plot_dbo_ladder_global.R (global trajectory). Reads data/rf_dbo_ladder_preds.rds —
# nothing is refitted, the same predictions and errors as the canonical ladder,
# partitioned differently.
#
# The station-trajectory component is the residual of the sequential decomposition: what
# is left at a station-year once the station effect, the basin-wide year effect and the
# region:year departure have all been removed. It is a per-row quantity, so squaring and
# summing by region partitions it exactly, for the observed values and the error alike.
# The totals reconstitute the canonical component (205.7 / 244.4 / -0.188 for family /
# LOSO / decomposed + Lat/Long), asserted below.
#
# NO AXIS CUT here, unlike the other three. Every estimate falls between -0.50 and +0.17,
# so there is no long negative tail to compress and a shared -0.72 to 1.04 axis would
# squash the whole figure into a thin band. The y range is set to the data instead.
#
# LOSO and train/test only. Skill pooled across taxa within a rung.
#
# Output: figures/dbo_ladder_station.{png,pdf}

suppressMessages(library(tidyverse))

MIN_RESID_DF <- 15
HOLD <- c("LOSO", "Train/test")
RUNG_LAB <- c(family = "Family (57)", class = "Class (7)", total = "Total (1)")
MOD_LAB <- c(static = "Static", dynamic = "Dynamic", svc = "Decomposed + Lat/Long")
COLS <- c("Family (57)" = "#9ECAE1", "Class (7)" = "#4292C6", "Total (1)" = "#08519C")
PT <- 2.8

# residual component, its sum of squares split by region
st_split <- function(v, reg, stn, yr, ryf) {
  f3 <- fitted(lm(v ~ factor(stn) + factor(yr) + factor(ryf)))
  tapply((v - f3)^2, reg, sum)
}

p <- readRDS("data/rf_dbo_ladder_preds.rds") %>%
  filter(holdout %in% HOLD) %>% mutate(ry = paste(DBOreg, year))

regs <- sort(unique(p$DBOreg))
acc <- p %>% group_split(rung, holdout, model) %>% map_dfr(function(x) {
  r <- x %>% group_split(taxon) %>% map_dfr(function(t) {
    if (nrow(t) - (n_distinct(t$stn) + n_distinct(t$ry)) < MIN_RESID_DF) return(NULL)
    e <- t$y - t$p
    se <- st_split(e, t$DBOreg, t$stn, t$year, t$ry)
    so <- st_split(t$y, t$DBOreg, t$stn, t$year, t$ry)
    tibble(part = regs, e = as.numeric(se[regs]), o = as.numeric(so[regs])) %>%
      replace_na(list(e = 0, o = 0))
  })
  if (!nrow(r)) return(NULL)
  r %>% group_by(part) %>%
    summarise(SS_obs = sum(o), SSE = sum(e), .groups = "drop") %>%
    mutate(rung = x$rung[1], holdout = x$holdout[1], model = x$model[1],
           skill = 1 - SSE / SS_obs)
})

chk <- acc %>% filter(rung == "family", holdout == "LOSO", model == "svc") %>%
  summarise(SS = sum(SS_obs), SSE = sum(SSE)) %>% mutate(skill = 1 - SSE / SS)
cat(sprintf("family / LOSO / svc, three regions recombined: SS %.1f, SSE %.1f, skill %+.3f",
            chk$SS, chk$SSE, chk$skill))
cat("   (canonical: 205.7 / 244.4 / -0.188)\n\n")
stopifnot(abs(chk$skill + 0.188) < 0.005)

CON <- setNames(paste0("DBO ", regs), regs)

d <- acc %>%
  mutate(contrast = factor(CON[part], CON),
         rung = factor(RUNG_LAB[rung], RUNG_LAB),
         holdout = factor(holdout, HOLD),
         model = factor(MOD_LAB[model], MOD_LAB))
stopifnot(!any(is.na(d$contrast)), !any(is.na(d$model)))

dodge <- position_dodge(width = 0.68, preserve = "single")

g <- ggplot(d, aes(contrast, skill, colour = rung, group = rung)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_linerange(aes(ymin = 0, ymax = skill), position = dodge, linewidth = 0.55) +
  geom_point(size = PT, position = dodge) +
  facet_grid(model ~ holdout) +
  scale_colour_manual(values = COLS, name = "Response") +
  scale_y_continuous(breaks = seq(-0.5, 0.2, 0.1), labels = function(x) sprintf("%.1f", x)) +
  coord_cartesian(ylim = c(-0.55, 0.22)) +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  labs(x = NULL, y = "Skill  (1 - SSE / SS)", title = "Station trajectory") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        plot.title = element_text(size = 11),
        legend.position = "bottom", legend.box = "horizontal",
        legend.title = element_text(size = 8.5), legend.text = element_text(size = 8))

ggsave("figures/dbo_ladder_station.png", g, width = 175, height = 152, units = "mm", dpi = 300)
ggsave("figures/dbo_ladder_station.pdf", g, width = 175, height = 152, units = "mm")
cat("saved -> figures/dbo_ladder_station.png\n\n")

print(as.data.frame(d %>% select(holdout, model, rung, part, skill) %>%
        pivot_wider(names_from = part, values_from = skill, names_prefix = "DBO ") %>%
        arrange(holdout, model, rung) %>%
        mutate(across(-(1:3), ~ round(.x, 3)))), row.names = FALSE)

cat("\nshare of the station-trajectory variance carried by each band (%):\n")
print(as.data.frame(d %>% filter(model == MOD_LAB[["svc"]]) %>%
        group_by(holdout, rung) %>% mutate(sh = round(100 * SS_obs / sum(SS_obs), 1)) %>%
        ungroup() %>% select(holdout, rung, part, sh) %>%
        pivot_wider(names_from = part, values_from = sh, names_prefix = "DBO ")),
      row.names = FALSE)
