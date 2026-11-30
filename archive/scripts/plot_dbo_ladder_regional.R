# Ladder figure, REGIONAL TRAJECTORY only, split by region.
#
# Sibling of scripts/plot_dbo_ladder_spatial.R, which does the same for the abundance
# distribution. Reads data/rf_dbo_ladder_preds.rds — nothing is refitted, the same
# predictions and errors as the canonical ladder, partitioned differently.
#
# The regional-trajectory component is the region:year effect beyond station and year, so
# it already describes how each band departs from the basin-wide signal. Splitting it by
# region asks that question band by band: does the model capture how DBO 1's trajectory
# differs from the basin's, how DBO 2's does, how DBO 3's does?
#
# There is no "across regions" bar here, unlike the abundance figure. The between-band
# contrast is time-invariant and lives entirely in the station effect; the region:year
# term is what is left after both the station and year effects are removed, so it has no
# across-band part to separate out.
#
# HOW THE SPLIT WORKS. The value of the region:year projection at a row depends on that
# row's region and year, and every row belongs to exactly one region, so squaring and
# summing by region partitions the component's sum of squares exactly — for the observed
# values and for the error alike. Unlike the within-region station contrasts of the
# abundance figure, the three regions' interaction terms are not mutually orthogonal
# (they are constrained to cancel within a year), so this is a partition of the SUM OF
# SQUARES by row rather than of the subspace. The totals still reconstitute the canonical
# component exactly, asserted below.
#
# LOSO and train/test only. Skill pooled across taxa within a rung.
#
# Output: figures/dbo_ladder_regional.{png,pdf}

suppressMessages(library(tidyverse))

MIN_RESID_DF <- 15
HOLD <- c("LOSO", "Train/test")
RUNG_LAB <- c(family = "Family (57)", class = "Class (7)", total = "Total (1)")
MOD_LAB <- c(static = "Static", dynamic = "Dynamic", svc = "Decomposed + Lat/Long")
COLS <- c("Family (57)" = "#9ECAE1", "Class (7)" = "#4292C6", "Total (1)" = "#08519C")

# region:year component, its sum of squares split by region
ry_split <- function(v, reg, stn, yr, ryf) {
  f2 <- fitted(lm(v ~ factor(stn) + factor(yr)))
  f3 <- fitted(lm(v ~ factor(stn) + factor(yr) + factor(ryf)))
  tapply((f3 - f2)^2, reg, sum)
}

p <- readRDS("data/rf_dbo_ladder_preds.rds") %>%
  filter(holdout %in% HOLD) %>% mutate(ry = paste(DBOreg, year))

regs <- sort(unique(p$DBOreg))
acc <- p %>% group_split(rung, holdout, model) %>% map_dfr(function(x) {
  r <- x %>% group_split(taxon) %>% map_dfr(function(t) {
    if (nrow(t) - (n_distinct(t$stn) + n_distinct(t$ry)) < MIN_RESID_DF) return(NULL)
    e <- t$y - t$p
    se <- ry_split(e, t$DBOreg, t$stn, t$year, t$ry)
    so <- ry_split(t$y, t$DBOreg, t$stn, t$year, t$ry)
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
cat("   (canonical: 87.4 / 36.7 / +0.580)\n\n")
stopifnot(abs(chk$skill - 0.580) < 0.005)

# ---- figure: same grammar as the canonical ladder ----------------------------------------
CON <- setNames(paste0("DBO ", regs), regs)
PT    <- 2.8                          # fixed point size; the size aesthetic is gone
FLOOR <- -0.5
GUT   <- -0.72
HIDE  <- 99

d <- acc %>%
  group_by(rung, holdout, model) %>% mutate(share = SS_obs / sum(SS_obs)) %>% ungroup() %>%
  mutate(contrast = factor(CON[part], CON),
         rung = factor(RUNG_LAB[rung], RUNG_LAB),
         holdout = factor(holdout, HOLD),
         model = factor(MOD_LAB[model], MOD_LAB),
         off = skill < FLOOR,
         y_pt = ifelse(off, HIDE, skill),
         y_tri = ifelse(off, FLOOR, HIDE),
         y_lab = ifelse(off, FLOOR - 0.055, HIDE),
         lab = ifelse(off, sprintf("%.2f", skill), ""))
stopifnot(!any(is.na(d$contrast)), !any(is.na(d$model)))

dodge <- position_dodge(width = 0.68, preserve = "single")

g <- ggplot(d, aes(contrast, skill, colour = rung, group = rung)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = GUT, ymax = FLOOR,
           fill = "grey94", colour = NA) +
  geom_hline(yintercept = FLOOR, colour = "grey70", linewidth = 0.3, linetype = "13") +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_linerange(aes(ymin = 0, ymax = pmax(skill, FLOOR)),
                 position = dodge, linewidth = 0.55) +
  geom_point(aes(y = y_pt), size = PT, position = dodge) +
  geom_point(aes(y = y_tri), shape = 17, size = 1.5, position = dodge,
             show.legend = FALSE) +
  geom_text(aes(y = y_lab, label = lab), position = dodge, angle = 90, hjust = 1,
            size = 1.95, show.legend = FALSE) +
  facet_grid(model ~ holdout) +
  scale_colour_manual(values = COLS, name = "Response") +
  scale_y_continuous(breaks = c(-0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8, 1.0),
                     labels = function(x) sprintf("%.1f", x)) +
  coord_cartesian(ylim = c(GUT, 1.04)) +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  labs(x = NULL, y = "Skill  (1 - SSE / SS)",
       title = "Regional trajectory") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        plot.title = element_text(size = 11),
        legend.position = "bottom", legend.box = "horizontal",
        legend.title = element_text(size = 8.5), legend.text = element_text(size = 8))

ggsave("figures/dbo_ladder_regional.png", g, width = 175, height = 152, units = "mm", dpi = 300)
ggsave("figures/dbo_ladder_regional.pdf", g, width = 175, height = 152, units = "mm")
cat("saved -> figures/dbo_ladder_regional.png\n\n")

print(as.data.frame(d %>% select(holdout, model, rung, part, skill) %>%
        pivot_wider(names_from = part, values_from = skill, names_prefix = "DBO ") %>%
        arrange(holdout, model, rung) %>%
        mutate(across(-(1:3), ~ round(.x, 3)))), row.names = FALSE)

cat("\nshare of the regional-trajectory variance carried by each band (%):\n")
print(as.data.frame(d %>% filter(model == MOD_LAB[["svc"]]) %>%
        group_by(holdout, rung) %>% mutate(sh = round(100 * share, 1)) %>% ungroup() %>%
        select(holdout, rung, part, sh) %>%
        pivot_wider(names_from = part, values_from = sh, names_prefix = "DBO ")),
      row.names = FALSE)
