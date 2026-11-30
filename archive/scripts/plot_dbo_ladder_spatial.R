# Ladder figure, abundance distribution only, split by spatial contrast.
#
# Reads data/rf_dbo_ladder_preds.rds (scripts/fit_rf_dbo_ladder.R). Nothing is refitted --
# the same predictions and the same errors as the canonical ladder figure, partitioned
# differently.
#
# WHY. In the canonical decomposition the abundance-distribution component is the station
# main effect over all 16 stations, so it contains the between-region contrast and the
# within-region one together. Those are orthogonal, and at the family level under LOSO
# they split 52 / 48:
#
#     between regions (2 df)    SS 223.4   SSE  19.3   skill +0.914
#     within region  (13 df)    SS 208.5   SSE 251.7   skill -0.208
#     total = pooled abundance  SS 431.9   SSE 271.0   skill +0.373
#
# So the headline number is a blend of a contrast the model nails and one it fails. This
# figure separates them, and further splits the within-region part by region -- a
# within-region station contrast is zero outside its own region, so squaring and summing
# by region partitions it exactly.
#
# Four bars per panel:
#   Across regions   the 2-df contrast among the three DBO bands (the latitudinal gradient)
#   Within DBO 1/2/3 the station contrasts inside each band, 4, 3 and 6 df
#
# Construction follows the canonical order, station entered before year, so
#   region + station|region = the canonical abundance-distribution component exactly.
# Asserted below.
#
# LOSO and train/test only; LORO is dropped. Skill pooled across taxa within a rung.
#
# Output: figures/dbo_ladder_spatial.{png,pdf}

suppressMessages(library(tidyverse))

MIN_RESID_DF <- 15
HOLD <- c("LOSO", "Train/test")
RUNG_LAB <- c(family = "Family (57)", class = "Class (7)", total = "Total (1)")
MOD_LAB <- c(static = "Static", dynamic = "Dynamic", svc = "Decomposed + Lat/Long")
CON <- c("Across\nregions", "Within\nDBO 1", "Within\nDBO 2", "Within\nDBO 3")
COLS <- c("Family (57)" = "#9ECAE1", "Class (7)" = "#4292C6", "Total (1)" = "#08519C")

# region part and the per-region within part of the station main effect
split_station <- function(v, reg, stn) {
  f_reg <- fitted(lm(v ~ factor(reg)))
  f_stn <- fitted(lm(v ~ factor(reg) + factor(stn)))
  list(across = sum((f_reg - mean(v))^2),
       within = tapply((f_stn - f_reg)^2, reg, sum))
}

p <- readRDS("data/rf_dbo_ladder_preds.rds") %>%
  filter(holdout %in% HOLD) %>% mutate(ry = paste(DBOreg, year))

regs <- sort(unique(p$DBOreg))
acc <- p %>% group_split(rung, holdout, model) %>% map_dfr(function(x) {
  r <- x %>% group_split(taxon) %>% map_dfr(function(t) {
    if (nrow(t) - (n_distinct(t$stn) + n_distinct(t$ry)) < MIN_RESID_DF) return(NULL)
    e <- t$y - t$p
    se <- split_station(e, t$DBOreg, t$stn); so <- split_station(t$y, t$DBOreg, t$stn)
    g <- function(z) c(z$across, setNames(as.numeric(z$within[regs]), regs))
    tibble(part = c("across", regs), e = g(se), o = g(so)) %>%
      replace_na(list(e = 0, o = 0))
  })
  if (!nrow(r)) return(NULL)
  r %>% group_by(part) %>%
    summarise(SS_obs = sum(o), SSE = sum(e), .groups = "drop") %>%
    mutate(rung = x$rung[1], holdout = x$holdout[1], model = x$model[1],
           n_taxa = n_distinct(x$taxon), skill = 1 - SSE / SS_obs)
})

# the four parts must reconstitute the canonical abundance component
chk <- acc %>% filter(rung == "family", holdout == "LOSO", model == "svc") %>%
  summarise(SS = sum(SS_obs), SSE = sum(SSE)) %>% mutate(skill = 1 - SSE / SS)
cat(sprintf("family / LOSO / svc, four parts recombined: SS %.1f, SSE %.1f, skill %+.3f",
            chk$SS, chk$SSE, chk$skill))
cat("   (canonical: 431.9 / 271.0 / +0.373)\n\n")
stopifnot(abs(chk$skill - 0.373) < 0.005)

# lookup rather than ifelse(): ifelse evaluates both branches, so as.integer("across")
# fires a coercion warning even though that branch is never used
CONMAP <- setNames(CON, c("across", regs))

# Same grammar as the canonical ladder figure: stems from zero, point size = that
# contrast's share of the observed variance, y axis cut with the off-scale estimates as
# triangles and their printed values in a grey gutter. Skill is never transformed.
PT    <- 2.8                          # fixed point size; the size aesthetic is gone
FLOOR <- -0.5
GUT   <- -0.72
HIDE  <- 99                         # parked above the view, so coord_cartesian clips it

d <- acc %>%
  group_by(rung, holdout, model) %>% mutate(share = SS_obs / sum(SS_obs)) %>% ungroup() %>%
  mutate(contrast = factor(CONMAP[part], CON),
         rung = factor(RUNG_LAB[rung], RUNG_LAB),
         holdout = factor(holdout, HOLD),
         model = factor(MOD_LAB[model], MOD_LAB),
         off = skill < FLOOR,
         y_pt = ifelse(off, HIDE, skill),
         y_tri = ifelse(off, FLOOR, HIDE),
         y_lab = ifelse(off, FLOOR - 0.055, HIDE),
         lab = ifelse(off, sprintf("%.2f", skill), ""))
stopifnot(!any(is.na(d$contrast)), !any(is.na(d$model)))

# every layer carries all three rungs at every x, and preserve = "single" fixes the slot
# width -- filtering rows out of a layer re-spaces the survivors off their own stems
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
       title = "Abundance distribution by region") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        plot.title = element_text(size = 11),
        axis.text.x = element_text(size = 7.5, lineheight = 0.9),
        legend.position = "bottom", legend.box = "horizontal",
        legend.title = element_text(size = 8.5), legend.text = element_text(size = 8))

ggsave("figures/dbo_ladder_spatial.png", g, width = 180, height = 152, units = "mm", dpi = 300)
ggsave("figures/dbo_ladder_spatial.pdf", g, width = 180, height = 152, units = "mm")
cat("saved -> figures/dbo_ladder_spatial.png\n\n")

print(as.data.frame(d %>% select(holdout, model, rung, part, skill) %>%
        pivot_wider(names_from = part, values_from = skill) %>%
        arrange(holdout, model, rung) %>%
        mutate(across(-(1:3), ~ round(.x, 3)))), row.names = FALSE)

cat("\nshare of the abundance-distribution variance carried by each contrast (%):\n")
print(as.data.frame(d %>% filter(model == MOD_LAB[["svc"]]) %>%
        group_by(holdout, rung) %>% mutate(sh = round(100 * SS_obs / sum(SS_obs), 1)) %>%
        ungroup() %>% select(holdout, rung, part, sh) %>%
        pivot_wider(names_from = part, values_from = sh)), row.names = FALSE)
