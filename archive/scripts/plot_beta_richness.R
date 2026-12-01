# Community turnover predictions (GDM), 3 x 3. Formerly fig5 of scripts/08_plot_figures.R;
# archived on 2026-12-01 together with archive/scripts/06_fit_beta_richness.R.
#
# Run from the project root after archive/scripts/06_fit_beta_richness.R.
# Input   archive/data/beta_richness_preds.rds
# Output  archive/figures/beta_richness.{png,pdf}

suppressMessages(library(tidyverse))

#
# Community turnover (beta) from archive/data/beta_richness_preds.rds (written by
# archive/scripts/06_fit_beta_richness.R), observed against predicted Bray-Curtis dissimilarity:
#
#   row 1  spatial turnover within DBO 1, DBO 2, DBO 3
#   row 2  spatial turnover between DBO 1 - DBO 2, DBO 1 - DBO 3, DBO 2 - DBO 3
#   row 3  temporal turnover within DBO 1, DBO 2, DBO 3
#
# TRAIN/TEST ONLY. Each panel's strip carries its prediction skill. No text is drawn inside the
# panels; r, n and the pooled spatial and temporal skills are printed to the console. Drawn as
# ONE faceted plot so all nine panels are square and aligned.
#
# Why the spatial panels are split by region pair. The pooled spatial scatter is bimodal:
# within-region pairs sit near Bray-Curtis 0.32, cross-region pairs near 0.49, and that
# split alone carries much of the pooled correlation -- centring within region-pair group
# drops r from 0.755 to 0.482. Conditioning on the group shows what fine-grained ability
# remains: essentially all of it is within DBO 3, the best-sampled band, while every
# cross-region group has near-zero or negative skill.
#
# The temporal row has three panels rather than six: temporal pairs are same-station by
# construction, so they always fall inside one band and no cross-region pairs exist.
#
# The spatial panels share one range, computed over all predictions and observations, with equal
# axes. The temporal panels are drawn on their own, tighter ranges, because on the shared one
# their points occupy a corner and most of the panel is empty. (Each panel's range is pinned by
# two invisible points at the corners of its range; the scales are otherwise free.) The two
# temporal axes are not on the same range as each other either -- predictions span 0.19 to 0.38
# while observations span 0.06 to 0.39, which is the compression the row is there to show. The
# panels are kept SQUARE even so, which means THE 1:1 LINE IN THE TEMPORAL ROW IS NOT AT 45
# DEGREES. It is still the correct 1:1 reference and the skill values are unaffected, but the
# apparent slope of the point cloud relative to it cannot be read off by eye the way it can in
# the spatial rows. TEMPORAL DISSIMILARITIES ARE ALSO SMALLER than spatial ones (mean 0.23
# against 0.42), so the temporal row is magnified relative to the spatial rows.
#
# In every panel: faint line is 1:1 (the skill reference), heavy translucent line is the
# pooled fit within that panel. Temporal points sit systematically ABOVE the 1:1 -- observed
# turnover exceeds predicted -- which is the sampling floor: two grabs from one station in
# different years differ for reasons no environmental model can anticipate. Skill is
# therefore scored against the mean observed dissimilarity, asking whether the model
# explains VARIATION in turnover rather than its absolute level.
#
# Output: archive/figures/beta_richness.{png,pdf}

invisible(local({
  glev <- c("Within DBO 1", "Within DBO 2", "Within DBO 3",
            "DBO 1 - DBO 2", "DBO 1 - DBO 3", "DBO 2 - DBO 3")
  tlev <- paste("DBO", 1:3)
  # Goldfinch palette: within-region pairs gold, between-region pairs the dark step of the gold
  # ramp. Temporal pairs are same-station, so always within a region, and take the gold.
  kcols <- c("Within region" = "#E09A42", "Between regions" = "#68481F")
  kalpha <- c("Within region" = 0.5, "Between regions" = 0.35)   # gold is lighter, needs more

  allp <- readRDS("archive/data/beta_richness_preds.rds") %>% filter(holdout == "Train/test")
  rng <- range(c(allp$obs, allp$pred))          # shared by the spatial panels
  skill_of <- function(o, p) 1 - sum((o - p)^2) / sum((o - mean(o))^2)

  spat <- allp %>% filter(model == "Spatial turnover") %>%
    mutate(block = "spatial", grp = factor(regpair, glev))
  temp <- allp %>% filter(model == "Temporal turnover") %>%
    mutate(block = "temporal", grp = factor(sub("^Within ", "", regpair), tlev), kind = "Within region")
  stopifnot(!anyNA(spat$grp), !anyNA(temp$grp), all(spat$kind %in% names(kcols)))
  cw <- spat %>% group_by(grp) %>% mutate(o = obs - mean(obs), p = pred - mean(pred)) %>% ungroup()
  cat(sprintf("spatial pooled: r %+.3f, skill %+.3f | within-group centred r %+.3f\n",
              cor(spat$obs, spat$pred), skill_of(spat$obs, spat$pred), cor(cw$o, cw$p)))
  cat(sprintf("temporal pooled: r %+.3f, skill %+.3f\n",
              cor(temp$obs, temp$pred), skill_of(temp$obs, temp$pred)))

  # one facet per panel, in reading order, labelled "<what>\nprediction skill +0.00"
  d <- bind_rows(spat, temp) %>% mutate(id = paste(block, grp))
  ann <- d %>% group_by(block, grp, id) %>%
    summarise(n = n(), r = cor(obs, pred), skill = skill_of(obs, pred), .groups = "drop") %>%
    arrange(block, grp) %>%
    mutate(what = ifelse(block == "spatial",
                         ifelse(startsWith(as.character(grp), "Within"),
                                sub("Within", "Spatial, within", grp),
                                paste("Spatial,", grp)),
                         paste("Temporal, within", grp)),
           lab = sprintf("%s\nprediction skill %+.2f", what, skill))
  stopifnot(nrow(ann) == 9)
  d <- d %>% mutate(panel = factor(ann$lab[match(id, ann$id)], ann$lab))

  # each panel's range: the shared range for spatial panels, padded own ranges for temporal ones
  padr <- function(v, f = 0.05) range(v) + c(-1, 1) * f * diff(range(v))
  tx <- padr(temp$pred); ty <- padr(temp$obs)
  pin <- ann %>% select(block, id, lab) %>%
    mutate(pred = map(block, ~ if (.x == "spatial") rng else tx),
           obs  = map(block, ~ if (.x == "spatial") rng else ty)) %>%
    unnest(c(pred, obs)) %>% mutate(panel = factor(lab, ann$lab))
  # ticks: 0.2/0.4/0.6 on the wide spatial ranges; finer on the temporal ones, with no 0.40 x tick
  # colliding at the panel edge
  brk_x <- function(l) if (diff(l) > 0.3) c(0.2, 0.4, 0.6) else seq(0.20, 0.35, 0.05)
  brk_y <- function(l) if (diff(l) > 0.45) c(0.2, 0.4, 0.6) else seq(0.1, 0.4, 0.1)

  g6 <- ggplot(d, aes(pred, obs)) +
    geom_blank(data = pin) +
    geom_abline(slope = 1, intercept = 0, colour = scales::alpha("black", 0.25), linewidth = 0.4) +
    geom_point(aes(colour = kind, alpha = kind), size = 0.7, show.legend = FALSE) +
    geom_smooth(method = "lm", se = FALSE, formula = y ~ x,
                colour = scales::alpha("black", 0.55), linewidth = 0.9) +
    scale_colour_manual(values = kcols) + scale_alpha_manual(values = kalpha) +
    scale_x_continuous(breaks = brk_x) + scale_y_continuous(breaks = brk_y) +
    facet_wrap(~ panel, ncol = 3, scales = "free") +
    labs(x = "Predicted dissimilarity (Bray-Curtis)", y = "Observed dissimilarity (Bray-Curtis)",
         title = "Community turnover predictions") +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95", colour = "grey80"),
          strip.text = element_text(size = 8.5, lineheight = 1.05),
          plot.title = element_text(size = 10.5),
          aspect.ratio = 1)
  ggsave("archive/figures/beta_richness.png", g6, width = 180, height = 215, units = "mm", dpi = 300)
  ggsave("archive/figures/beta_richness.pdf", g6, width = 180, height = 215, units = "mm")
  cat("saved -> archive/figures/beta_richness.png\n\n")

  print(as.data.frame(ann %>% transmute(block, panel = as.character(grp), n,
                                        r = round(r, 3), skill = round(skill, 3))), row.names = FALSE)
}))
