# Ladder figure, GLOBAL TRAJECTORY only, pooled.
#
# Third of the per-component set, alongside scripts/plot_dbo_ladder_spatial.R (abundance
# distribution, split across / within bands) and scripts/plot_dbo_ladder_regional.R
# (regional trajectory, split by band). Each component is shown split the way that makes
# sense for it, and for the global trajectory that means NOT split at all: it is the year
# effect common to the whole basin, so a per-band version of it does not exist — anything
# band-specific has already been taken out into the region:year term.
#
# So the axes carry the other two things that vary: model type on x, response definition
# by colour, holdout by panel.
#
# Reads data/rf_dbo_ladder_skill.rds (scripts/fit_rf_dbo_ladder.R) — the canonical skill
# table, not recomputed. Point size is the share of the observed variance that the global
# trajectory carries within its rung, which is small: 13.5% at family level under LOSO and
# 1.0-3.6% elsewhere.
#
# Output: figures/dbo_ladder_global.{png,pdf}

suppressMessages(library(tidyverse))

HOLD <- c("LOSO", "Train/test")
RUNG_LAB <- c(family = "Family (57)", class = "Class (7)", total = "Total (1)")
MOD_LAB <- c(static = "Static", dynamic = "Dynamic", svc = "Decomposed +\nLat/Long")
COLS <- c("Family (57)" = "#9ECAE1", "Class (7)" = "#4292C6", "Total (1)" = "#08519C")
PT <- 2.8                             # fixed point size; the size aesthetic is gone
FLOOR <- -0.5; GUT <- -0.72; HIDE <- 99

s <- readRDS("data/rf_dbo_ladder_skill.rds") %>% filter(holdout %in% HOLD)

d <- s %>% filter(component != "pooled") %>%
  group_by(rung, holdout, model) %>% mutate(share = SS_obs / sum(SS_obs)) %>% ungroup() %>%
  filter(component == "global") %>%
  mutate(rung = factor(RUNG_LAB[rung], RUNG_LAB),
         holdout = factor(holdout, HOLD),
         model = factor(MOD_LAB[model], MOD_LAB),
         off = skill < FLOOR,
         y_pt = ifelse(off, HIDE, skill),
         y_tri = ifelse(off, FLOOR, HIDE),
         y_lab = ifelse(off, FLOOR - 0.055, HIDE),
         lab = ifelse(off, sprintf("%.2f", skill), ""))
stopifnot(!any(is.na(d$model)), nrow(d) == 18)

dodge <- position_dodge(width = 0.68, preserve = "single")

g <- ggplot(d, aes(model, skill, colour = rung, group = rung)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = GUT, ymax = FLOOR,
           fill = "grey94", colour = NA) +
  geom_hline(yintercept = FLOOR, colour = "grey70", linewidth = 0.3, linetype = "13") +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_linerange(aes(ymin = 0, ymax = pmax(skill, FLOOR)),
                 position = dodge, linewidth = 0.55) +
  geom_point(aes(y = y_pt), size = PT, position = dodge) +
  geom_point(aes(y = y_tri), shape = 17, size = 1.5, position = dodge, show.legend = FALSE) +
  geom_text(aes(y = y_lab, label = lab), position = dodge, angle = 90, hjust = 1,
            size = 1.95, show.legend = FALSE) +
  facet_wrap(~ holdout, nrow = 1) +
  scale_colour_manual(values = COLS, name = "Response") +
  scale_y_continuous(breaks = c(-0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8, 1.0),
                     labels = function(x) sprintf("%.1f", x)) +
  coord_cartesian(ylim = c(GUT, 1.02)) +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  labs(x = NULL, y = "Skill  (1 - SSE / SS)",
       title = "Global trajectory") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        plot.title = element_text(size = 11),
        axis.text.x = element_text(size = 8, lineheight = 0.9),
        legend.position = "bottom", legend.box = "horizontal",
        legend.title = element_text(size = 8.5), legend.text = element_text(size = 8))

ggsave("figures/dbo_ladder_global.png", g, width = 190, height = 98, units = "mm", dpi = 300)
ggsave("figures/dbo_ladder_global.pdf", g, width = 190, height = 98, units = "mm")
cat("saved -> figures/dbo_ladder_global.png\n\n")

print(as.data.frame(d %>% select(holdout, model, rung, SS_obs, SSE, skill, share) %>%
        mutate(across(c(SS_obs, SSE), ~ round(.x, 1)), skill = round(skill, 3),
               share = sprintf("%.1f%%", 100 * share)) %>%
        arrange(holdout, model, rung)), row.names = FALSE)
