# All GDM figures for the DBO community-turnover analysis.
# Reads data/gdm_dbo_preds.rds (written by scripts/fit_gdm_dbo.R) and produces the two
# canonical figures:
#
#   1. figures/fig6.{png,pdf}  spatial turnover by region pair
#   2. figures/fig7.{png,pdf}  temporal turnover
#
# TRAIN/TEST ONLY. LOSO has been retired from the workflow.
#
# Each panel title carries that panel's prediction skill, and the figure title the pooled one.
# No text is drawn inside the panels; r and n are printed to the console.
#
# Why the spatial figures are split by region pair. The pooled spatial scatter is bimodal:
# within-region pairs sit near Bray-Curtis 0.32, cross-region pairs near 0.49, and that
# split alone carries much of the pooled correlation -- centring within region-pair group
# drops r from 0.755 to 0.482. Conditioning on the
# group shows what fine-grained ability remains: essentially all of it is within DBO 3, the
# best-sampled band, while every cross-region group has near-zero or negative skill.
#
# The temporal figure is split by region too, but into THREE panels rather than six:
# temporal pairs are same-station by construction, so they always fall inside one band
# and no cross-region pairs exist. The panels are the three within-region groups, so the
# within/between contrast the spatial figure makes cannot be made here.
#
# The spatial figure is drawn on a range computed over both models' predictions; the
# temporal figure is drawn on its own, tighter ranges, because on the shared one its points
# occupy a corner and most of the panel is empty. The two temporal axes are not even on the
# same range as each other -- predictions span 0.19 to 0.38 while observations span 0.06 to
# 0.39, which is the compression the figure is there to show. The panels are kept SQUARE
# even so, which means the two axes carry different lengths per unit and THE 1:1 LINE IN
# THE TEMPORAL FIGURE IS NOT AT 45 DEGREES. It is still the correct 1:1 reference and the
# skill values are unaffected, but the apparent slope of the point cloud relative to it
# cannot be read off by eye the way it can in the spatial figure, where the axes are equal.
# The other consequence to keep in mind when reading the two figures together is that
# TEMPORAL DISSIMILARITIES ARE SMALLER than spatial ones (mean 0.23 against 0.42) and the
# temporal figure is magnified relative to the spatial one.
#
# In every panel: faint line is 1:1 (the skill reference), heavy translucent line is the
# pooled fit within that panel. Temporal points sit systematically ABOVE the 1:1 -- observed
# turnover exceeds predicted -- which is the sampling floor: two grabs from one station in
# different years differ for reasons no environmental model can anticipate. Skill is
# therefore scored against the mean observed dissimilarity, asking whether the model
# explains VARIATION in turnover rather than its absolute level.

suppressMessages(library(tidyverse))

glev <- c("Within DBO 1", "Within DBO 2", "Within DBO 3",
          "DBO 1 - DBO 2", "DBO 1 - DBO 3", "DBO 2 - DBO 3")
hlev <- "Train/test"
# Goldfinch palette: within-region pairs gold, between-region pairs the dark step of the gold
# ramp. Temporal pairs are same-station, so always within a region, and take the gold.
kcols <- c("Within region" = "#E09A42", "Between regions" = "#68481F")
kalpha <- c("Within region" = 0.5, "Between regions" = 0.35)   # gold is lighter, needs more
TEMP_COL <- "#E09A42"

allp <- readRDS("data/gdm_dbo_preds.rds") %>% mutate(holdout = factor(holdout, hlev))
rng <- range(c(allp$obs, allp$pred))          # shared by all three figures

skill_of <- function(o, p) 1 - sum((o - p)^2) / sum((o - mean(o))^2)

base_layers <- function(xlim = rng, ylim = xlim) list(
  geom_abline(slope = 1, intercept = 0,
              colour = scales::alpha("black", 0.25), linewidth = 0.4),
  geom_smooth(method = "lm", se = FALSE, formula = y ~ x,
              colour = scales::alpha("black", 0.55), linewidth = 0.9),
  coord_cartesian(xlim = xlim, ylim = ylim),
  labs(x = "Predicted dissimilarity (Bray-Curtis)",
       y = "Observed dissimilarity (Bray-Curtis)"),
  theme_bw(base_size = 10),
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        strip.text = element_text(size = 8.5),
        plot.title = element_text(size = 11),
        plot.subtitle = element_text(size = 8.5, colour = "grey30"),
        aspect.ratio = 1))

# "<panel> (prediction skill +0.00)" for each facet level
skill_strip <- function(ann, key) setNames(sprintf("%s (prediction skill %+.2f)", ann[[key]],
                                                   ann$skill), as.character(ann[[key]]))

# ---- fig6: spatial turnover by region pair ---------------------------------------------
spat <- allp %>% filter(model == "Spatial turnover") %>%
  mutate(regpair = factor(regpair, glev))

region_fig <- function(hold, stem, title) {
  d <- filter(spat, holdout == hold)
  ann <- d %>% group_by(regpair, kind) %>%
    summarise(n = n(), r = cor(obs, pred), skill = skill_of(obs, pred), .groups = "drop")
  cw <- d %>% group_by(regpair) %>%
    mutate(o = obs - mean(obs), p = pred - mean(pred)) %>% ungroup()
  cat(sprintf("%s pooled: r %+.3f, skill %+.3f | within-group centred r %+.3f\n", stem,
              cor(d$obs, d$pred), skill_of(d$obs, d$pred), cor(cw$o, cw$p)))
  p <- ggplot(d, aes(pred, obs)) + base_layers()[1] +
    geom_point(aes(colour = kind, alpha = kind), size = 0.8, show.legend = FALSE) +
    base_layers()[-1] +
    scale_colour_manual(values = kcols) + scale_alpha_manual(values = kalpha) +
    facet_wrap(~ regpair, nrow = 2, labeller = as_labeller(skill_strip(ann, "regpair"))) +
    labs(title = sprintf("%s (pooled prediction skill %+.2f)", title,
                         skill_of(d$obs, d$pred)))
  ggsave(sprintf("figures/%s.png", stem), p, width = 190, height = 145, units = "mm", dpi = 300)
  ggsave(sprintf("figures/%s.pdf", stem), p, width = 190, height = 145, units = "mm", dpi = 300)
  cat(sprintf("saved -> figures/%s.png\n", stem))
  ann %>% transmute(figure = stem, regpair, n, r = round(r, 3), skill = round(skill, 3))
}

out <- region_fig("Train/test", "fig6", "GDM spatial turnover by region pair, train/test")

# ---- fig7: temporal turnover, one panel per region -------------------------------------
tlev <- paste("DBO", 1:3)
temp <- allp %>% filter(model == "Temporal turnover") %>%
  mutate(region = factor(sub("^Within ", "", regpair), tlev))
stopifnot(!anyNA(temp$region))
ann_t <- temp %>% group_by(region) %>%
  summarise(n = n(), r = cor(obs, pred), skill = skill_of(obs, pred), .groups = "drop")
cat(sprintf("fig7 pooled: r %+.3f, skill %+.3f\n",
            cor(temp$obs, temp$pred), skill_of(temp$obs, temp$pred)))

padr <- function(v, f = 0.05) range(v) + c(-1, 1) * f * diff(range(v))
tx <- padr(temp$pred); ty <- padr(temp$obs)
p3 <- ggplot(temp, aes(pred, obs)) + base_layers(tx, ty)[1] +
  geom_point(colour = TEMP_COL, size = 0.8, alpha = kalpha[["Within region"]]) +
  base_layers(tx, ty)[-1] +
  scale_x_continuous(breaks = seq(0.20, 0.35, 0.05)) +   # no 0.40 tick colliding at panel edges
  facet_wrap(~ region, nrow = 1, labeller = as_labeller(skill_strip(ann_t, "region"))) +
  labs(title = sprintf("GDM temporal turnover (pooled prediction skill %+.2f)",
                       skill_of(temp$obs, temp$pred)))
ggsave("figures/fig7.png", p3, width = 185, height = 78, units = "mm", dpi = 300)
ggsave("figures/fig7.pdf", p3, width = 185, height = 78, units = "mm", dpi = 300)
cat("saved -> figures/fig7.png\n\n")

print(as.data.frame(out), row.names = FALSE)
cat("\n")
print(as.data.frame(ann_t %>% transmute(figure = "fig7", region, n,
      r = round(r, 3), skill = round(skill, 3))), row.names = FALSE)
