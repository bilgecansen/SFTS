# Sketch: the decomposition as a recipe, family richness, GAM dynamic, 2013-2019.
# Draft for a methods figure, not part of the pipeline. Run from the project root.
suppressMessages({
  library(tidyverse)
  library(patchwork)
})
source("scripts/functions.R")

COLR <- c("DBO 1" = "#E09A42", "DBO 2" = "#A26F30", "DBO 3" = "#68481F")
OBS <- "#3B2A14" # observed: near-black brown
PRD <- "#E09A42" # predicted: gold
GAP <- "#E9D9BF" # the gap between them
SHOW <- c("SLIP3", "SLIP5", "UTBS2", "UTBS4", "UTN2", "UTN7") # two stations per band
ONE <- "UTN2" # the station shown for the station trajectory

d <- readRDS("data/alpha_richness_preds.rds") %>%
  filter(model == "gam_dynamic") %>%
  mutate(band = paste("DBO", DBOreg))
qy <- four_parts(d$y, d$stn, d$year, d$DBOreg)
qp <- four_parts(d$p, d$stn, d$year, d$DBOreg)
r <- d %>%
  transmute(
    stn,
    band,
    year,
    y,
    p,
    oa = qy$abundance,
    og = qy$global,
    or = qy$regional,
    os = qy$station,
    pa = qp$abundance,
    pg = qp$global,
    pr = qp$regional,
    ps = qp$station,
    anom1 = y - mean(y) - oa, # after removing station means
    anom2 = anom1 - og # after removing the global trajectory
  )
sh <- filter(r, stn %in% SHOW)

sk <- readRDS("data/alpha_richness_skill.rds") %>% filter(model == "gam_dynamic")
sk <- setNames(sk$skill, sk$part)
bias <- readRDS("data/alpha_richness_bias.rds") %>% filter(model == "gam_dynamic")

# ---- look -------------------------------------------------------------------
YR <- scale_x_continuous(breaks = c(2013, 2019), expand = expansion(mult = 0.04))
theme_ill <- theme_void(base_size = 8) +
  theme(
    axis.line.x = element_line(colour = "grey70", linewidth = 0.3),
    axis.text.x = element_text(size = 6.5, colour = "grey45", margin = margin(t = 2)),
    plot.title = element_text(size = 8, face = "bold", hjust = 0, margin = margin(b = 1)),
    plot.subtitle = element_text(size = 7, colour = "grey30", hjust = 0, margin = margin(b = 3)),
    plot.margin = margin(6, 10, 6, 10),
    legend.position = "none"
  )
zero <- geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3)

# ---- left: the calculation, on the observed richness -------------------------
gm <- mean(r$y)
L0 <- ggplot(sh, aes(year, y, group = stn, colour = band)) +
  geom_hline(yintercept = gm, linetype = "22", colour = "grey35", linewidth = 0.4) +
  geom_line(linewidth = 0.5) +
  annotate("text", x = 2019.3, y = gm, label = "grand\nmean", hjust = 0, size = 2.3, colour = "grey35", lineheight = 0.9) +
  scale_colour_manual(values = COLR) +
  YR +
  coord_cartesian(xlim = c(2013, 2020.2), clip = "off") +
  labs(title = "0  Observed richness", subtitle = "Remove the grand mean") +
  theme_ill

L1 <- ggplot(sh, aes(year, y - gm, group = stn, colour = band)) +
  zero +
  geom_line(linewidth = 0.35, alpha = 0.45) +
  geom_line(aes(y = oa), linewidth = 1.3) +
  scale_colour_manual(values = COLR) +
  YR +
  labs(title = "1  Abundance distribution", subtitle = "Average each station over its years") +
  theme_ill

glob <- r %>% group_by(year) %>% summarise(og = mean(og), pg = mean(pg), .groups = "drop")
L2 <- ggplot(sh, aes(year, anom1, group = stn, colour = band)) +
  zero +
  geom_line(linewidth = 0.35, alpha = 0.45) +
  geom_line(data = glob, aes(year, og), inherit.aes = FALSE, linewidth = 1.3, colour = OBS) +
  scale_colour_manual(values = COLR) +
  YR +
  labs(title = "2  Global trajectory", subtitle = "Remove the station means, then average all stations each year") +
  theme_ill

reg <- r %>% group_by(band, year) %>% summarise(or = mean(or), pr = mean(pr), .groups = "drop")
L3 <- ggplot(sh, aes(year, anom2, group = stn, colour = band)) +
  zero +
  geom_line(linewidth = 0.35, alpha = 0.45) +
  geom_line(data = reg, aes(year, or, group = band, colour = band), linewidth = 1.3) +
  scale_colour_manual(values = COLR) +
  YR +
  labs(title = "3  Regional trajectory", subtitle = "Remove the global trajectory, then average each band each year") +
  theme_ill

L4 <- ggplot(sh, aes(year, os, group = stn, colour = band)) +
  zero +
  geom_line(linewidth = 0.6) +
  scale_colour_manual(values = COLR) +
  YR +
  labs(title = "4  Station trajectory", subtitle = "What is left") +
  theme_ill

# ---- right: the same steps on the predictions, observed against predicted ------
pm <- mean(r$p)
R0 <- ggplot() +
  annotate("rect", xmin = 0, xmax = 1, ymin = pm, ymax = gm, fill = GAP) +
  annotate("segment", x = 0, xend = 1, y = gm, yend = gm, colour = OBS, linewidth = 1.2) +
  annotate("segment", x = 0, xend = 1, y = pm, yend = pm, colour = PRD, linewidth = 1.2) +
  annotate("text", x = 1.04, y = gm, label = "observed mean", hjust = 0, size = 2.4, colour = OBS) +
  annotate("text", x = 1.04, y = pm, label = "predicted mean", hjust = 0, size = 2.4, colour = PRD) +
  coord_cartesian(xlim = c(0, 1.6), ylim = c(pm - 2.5, gm + 2.5)) +
  labs(title = sprintf("Bias  %+.0f%% of the observed mean", bias$pct), subtitle = "The level: the gap between the two means") +
  theme_ill +
  theme(axis.line.x = element_blank(), axis.text.x = element_blank())

ab <- r %>%
  distinct(stn, band, oa, pa) %>%
  arrange(oa) %>%
  mutate(i = row_number())
R1 <- ggplot(ab, aes(i)) +
  zero +
  geom_segment(aes(xend = i, y = oa, yend = pa), colour = GAP, linewidth = 2.2) +
  geom_point(aes(y = oa), colour = OBS, size = 1.8) +
  geom_point(aes(y = pa), colour = PRD, size = 1.8) +
  labs(title = sprintf("Abundance distribution  skill %+.2f", sk[["ab"]]), subtitle = "Station means, all 16 stations, ordered by the observed") +
  theme_ill +
  theme(axis.line.x = element_blank(), axis.text.x = element_blank())

R2 <- ggplot(glob, aes(year)) +
  zero +
  geom_ribbon(aes(ymin = pmin(og, pg), ymax = pmax(og, pg)), fill = GAP) +
  geom_line(aes(y = og), colour = OBS, linewidth = 1.1) +
  geom_line(aes(y = pg), colour = PRD, linewidth = 1.1) +
  YR +
  labs(title = sprintf("Global trajectory  skill %+.2f", sk[["tr_global"]]), subtitle = "Observed and predicted year effects") +
  theme_ill

R3 <- ggplot(reg, aes(year)) +
  zero +
  geom_ribbon(aes(ymin = pmin(or, pr), ymax = pmax(or, pr)), fill = GAP) +
  geom_line(aes(y = or), colour = OBS, linewidth = 0.9) +
  geom_line(aes(y = pr), colour = PRD, linewidth = 0.9) +
  facet_wrap(
    ~ factor(band, levels = names(COLR), labels = sprintf("%s  %+.2f", names(COLR), c(sk[["tr_1"]], sk[["tr_2"]], sk[["tr_3"]]))),
    nrow = 1
  ) +
  YR +
  labs(title = "Regional trajectory  skill by band", subtitle = "Observed and predicted band departures") +
  theme_ill +
  theme(
    strip.text = element_text(size = 6.8, colour = "grey25", margin = margin(b = 2)),
    panel.spacing = unit(4, "mm"),
    axis.text.x = element_blank()
  )

one <- filter(r, stn == ONE)
R4 <- ggplot(one, aes(year)) +
  zero +
  geom_ribbon(aes(ymin = pmin(os, ps), ymax = pmax(os, ps)), fill = GAP) +
  geom_line(aes(y = os), colour = OBS, linewidth = 1.1) +
  geom_line(aes(y = ps), colour = PRD, linewidth = 1.1) +
  YR +
  labs(title = sprintf("Station trajectory  skill %+.2f", sk[["st"]]), subtitle = sprintf("Observed and predicted, one station (%s)", ONE)) +
  theme_ill

# ---- arrows between the columns ---------------------------------------------
arrow_p <- ggplot() +
  annotate("segment", x = 0, xend = 1, y = 0, yend = 0, colour = "grey55", linewidth = 0.5, arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
  coord_cartesian(xlim = c(-0.1, 1.1), ylim = c(-1, 1)) +
  theme_void()

head_l <- ggplot() +
  annotate("text", x = 0, y = 0, label = "The calculation, on the observed values\n(6 of 16 stations drawn; colours are the bands)", hjust = 0, size = 2.7, fontface = "bold", lineheight = 0.95) +
  coord_cartesian(xlim = c(0, 1), clip = "off") +
  theme_void()
head_r <- ggplot() +
  annotate("text", x = 0, y = 0.35, label = "The same steps on the predictions", hjust = 0, size = 2.7, fontface = "bold") +
  annotate("segment", x = 0, xend = 0.07, y = -0.45, yend = -0.45, colour = OBS, linewidth = 1.1) +
  annotate("text", x = 0.09, y = -0.45, label = "observed", hjust = 0, size = 2.5) +
  annotate("segment", x = 0.3, xend = 0.37, y = -0.45, yend = -0.45, colour = PRD, linewidth = 1.1) +
  annotate("text", x = 0.39, y = -0.45, label = "predicted", hjust = 0, size = 2.5) +
  annotate("rect", xmin = 0.6, xmax = 0.67, ymin = -0.62, ymax = -0.28, fill = GAP) +
  annotate("text", x = 0.69, y = -0.45, label = "the gap (error)", hjust = 0, size = 2.5) +
  coord_cartesian(xlim = c(0, 1), ylim = c(-1, 1), clip = "off") +
  theme_void()
foot <- ggplot() +
  annotate("text", x = 0, y = 0, label = "Skill of each part  =  1  -  (sum of squared gaps) / (sum of squared observed values)", hjust = 0, size = 2.8, colour = "grey20") +
  coord_cartesian(xlim = c(0, 1), clip = "off") +
  theme_void()

g <- wrap_plots(
  head_l, plot_spacer(), head_r,
  L0, arrow_p, R0,
  L1, arrow_p, R1,
  L2, arrow_p, R2,
  L3, arrow_p, R3,
  L4, arrow_p, R4,
  foot, plot_spacer(), plot_spacer(),
  ncol = 3,
  widths = c(1, 0.12, 1.25),
  heights = c(0.35, 1, 1, 1, 1, 1, 0.25)
)
ggsave("docs/drafts/recipe_figure_sketch.png", g, width = 180, height = 230, units = "mm", dpi = 300)
