# Main figure for the manuscript.
#
# For each cell -- one component, one region or aggregate, one aggregation rung -- this reports
# the skill of the BEST-PERFORMING model among the five fitted by scripts/fit_ladder.R:
# three random forests (static, dynamic, decomposed + Lat/Long) and two hierarchical GAMs
# (static, dynamic). Which model wins varies by cell, is not shown on the figure, and is
# printed to the console.
#
# TWO ENCODINGS ON EACH POINT. Colour is the aggregation rung (family / class / total);
# SHAPE is the model that won that cell, so the reader can see at a glance which model class
# carries which part of the decomposition without the numbers being split across figures.
# Off-scale markers are OPEN triangles, since the filled triangle now means RF decomposed.
#
# Reads data/ladder_preds.rds -- nothing is refitted, those predictions repartitioned.
#
# Every part is a piece of the same four-way decomposition (station -> year -> region:year ->
# residual) and each row's parts recombine to the canonical component, asserted below.
#
# ONE FIGURE, three panels:
#
#   Abundance distribution        the station effect, pooled over the whole network.
#   Global and regional           the network-wide year effect (leftmost), then each
#     trajectory                  band's departure from it.
#   Station trajectory            what is left at one station in one year, pooled.
#
# ONLY THE REGIONAL TRAJECTORY IS SPLIT BY BAND. The abundance distribution and the station
# trajectory are network-wide quantities here; earlier versions split the first into its
# between- and within-band parts and the second by band, which added eight points without
# adding a distinction the argument uses.
#
# WHAT THIS FIGURE DOES NOT SHOW is the level itself. Every component is a deviation from a
# taxon's grand mean, so a model that is uniformly too low scores the same as one that is
# not. That piece is figures/fig3.png, and the two together account for the whole of
# the squared error:
#
#   SSE_total = n * bias^2 + SSE_abundance + SSE_global + SSE_regional + SSE_station
#
# TRAIN/TEST ONLY. LOSO has been retired from the workflow.
#
# SELECTION CAVEAT. Taking the maximum over five models is selection on the test data and is
# optimistic relative to naming a model in advance. The console output reports how much the
# maximum exceeds the decomposed + Lat/Long forest, the natural pre-specified choice, so the
# size of that optimism is on record.
#
# Output: figures/fig2.{png,pdf}

suppressMessages(library(tidyverse))




MIN_RESID_DF <- 15
HOLD <- "Train/test"
# Counts are the taxa that survive the prevalence and residual-df filters and are therefore
# actually plotted, computed from the predictions rather than hard-coded, because a different
# train/test boundary keeps a different set. Canonically 29 of 57 families and 6 of 8 classes.
RUNG_LAB <- NULL; COLS <- NULL          # set below, once the predictions are read
# Palette from the Goldfinch painting: one gold ramp, gold darkened toward black in sRGB to
# CIE lightness 69 / 51 / 33. The off-white (#F2F0EF) grounds negative skill; black is the ink.
PAL <- c(family = "#E09A42", class = "#A26F30", total = "#68481F")
rung_labels <- function(p, min_resid_df) {
  k <- p %>% filter(model == model[1]) %>% mutate(ry = paste(DBOreg, year)) %>%
    group_by(rung, taxon) %>%
    summarise(ok = n() - (n_distinct(stn) + n_distinct(ry)) >= min_resid_df, .groups = "drop") %>%
    group_by(rung) %>% summarise(n = sum(ok), .groups = "drop")
  setNames(sprintf("%s (%d)", c(family = "Family", class = "Class", total = "Total")[k$rung], k$n),
           k$rung)[c("family", "class", "total")]
}
# Axis range is set to the data: best-per-cell skill spans -0.135 to +0.391, so the panel runs
# -0.15 to the next 0.05 above the maximum. FLOOR is the off-scale threshold and the grey
# gutter below it is drawn ONLY if some cell actually falls there, so the mechanism survives a
# future refit without costing empty space now.
PT <- 3.6; FLOOR <- -0.15; GUT <- -0.24; HIDE <- 99
# shape = the model that won that cell. Filled shapes only, so colour still reads as the rung.
MSHAPE <- c(rf_static = 15, rf_dynamic = 16, rf_svc = 17,
            gam_static = 18, gam_dynamic = 8)
MLAB   <- c(rf_static = "RF static", rf_dynamic = "RF dynamic", rf_svc = "RF decomposed",
            gam_static = "GAM static", gam_dynamic = "GAM dynamic")

p <- readRDS("data/ladder_preds.rds") %>%
  filter(holdout %in% HOLD) %>% mutate(ry = paste(DBOreg, year))
regs <- sort(unique(p$DBOreg))
RUNG_LAB <- rung_labels(p, MIN_RESID_DF)
COLS <- setNames(as.character(PAL[names(RUNG_LAB)]), RUNG_LAB)

# ---- every part of the decomposition, per taxon --------------------------------------
parts_of <- function(t) {
  g <- function(v) {
    f1 <- fitted(lm(v ~ factor(t$stn)))
    f2 <- fitted(lm(v ~ factor(t$stn) + factor(t$year)))
    f3 <- fitted(lm(v ~ factor(t$stn) + factor(t$year) + factor(t$ry)))
    by_reg <- function(x) as.numeric(tapply(x, t$DBOreg, sum)[regs])
    c(sum((f1 - mean(v))^2),                                  # abundance, network-wide
      sum((f2 - f1)^2), by_reg((f3 - f2)^2),                  # global, regional by band
      sum((v - f3)^2))                                        # station, network-wide
  }
  key <- c("ab", "tr_global", paste0("tr_", regs), "st")
  tibble(part = key, e = g(t$y - t$p), o = g(t$y)) %>% replace_na(list(e = 0, o = 0))
}

acc <- p %>% group_split(rung, holdout, model) %>% map_dfr(function(x) {
  r <- x %>% group_split(taxon) %>% map_dfr(function(t) {
    if (nrow(t) - (n_distinct(t$stn) + n_distinct(t$ry)) < MIN_RESID_DF) return(NULL)
    parts_of(t) })
  if (!nrow(r)) return(NULL)
  r %>% group_by(part) %>% summarise(SS_obs = sum(o), SSE = sum(e), .groups = "drop") %>%
    mutate(rung = x$rung[1], holdout = x$holdout[1], model = x$model[1],
           skill = 1 - SSE / SS_obs)
})

# the parts must recombine to the canonical components
old <- readRDS("data/ladder_skill.rds")
chk <- function(pre, comp) {
  a <- acc %>% filter(rung == "family", holdout == "Train/test", model == "rf_svc",
                      str_starts(part, pre)) %>%
    summarise(s = 1 - sum(SSE) / sum(SS_obs)) %>% pull(s)
  b <- old %>% filter(rung == "family", holdout == "Train/test", model == "rf_svc",
                      component == comp) %>% pull(skill)
  cat(sprintf("  %-10s recombined %+.3f vs canonical %+.3f\n", comp, a, b))
  stopifnot(abs(a - b) < 0.005)
}
cat("family / train-test / decomposed + Lat/Long forest:\n")
chk("ab", "abundance"); chk("tr_g", "global"); chk("tr_[123]", "regional")
chk("st", "station")

# ---- best model per cell ---------------------------------------------------------------
best <- acc %>% group_by(rung, holdout, part) %>%
  slice_max(skill, n = 1, with_ties = FALSE) %>% ungroup()

svc <- acc %>% filter(model == "rf_svc") %>% select(rung, holdout, part, svc = skill)
cat(sprintf("\nbest model beats decomposed + Lat/Long by a median of %+.3f (max %+.3f)\n",
            median(left_join(best, svc, by = c("rung","holdout","part"))$skill -
                   left_join(best, svc, by = c("rung","holdout","part"))$svc),
            max(left_join(best, svc, by = c("rung","holdout","part"))$skill -
                left_join(best, svc, by = c("rung","holdout","part"))$svc)))
cat("\nwhich model wins, by cell\n")
print(as.data.frame(best %>% count(holdout, model) %>%
        pivot_wider(names_from = model, values_from = n, values_fill = 0)),
      row.names = FALSE)

# ---- assemble ---------------------------------------------------------------------------
LAB <- c(ab = "All regions", tr_global = "Global", tr_1 = "DBO 1", tr_2 = "DBO 2",
         tr_3 = "DBO 3", st = "All regions")
# One shared level order across panels, with the two aggregate categories ahead of the
# bands. free_x drops the unused levels in each panel, so the single-category panels show
# just "All regions" and "Global" sits leftmost in the trajectory panel.
XLEV <- c("All regions", "Global", "DBO 1", "DBO 2", "DBO 3")
PANEL <- list(
  # panel letters lead the title; the indent lines the second row up under the first word
  ab = list(lev = "ab", title = "a  Abundance\n    distribution"),
  tr = list(lev = c("tr_global","tr_1","tr_2","tr_3"),
            title = "b  Global and regional trajectory"),
  st = list(lev = "st", title = "c  Station\n    trajectory"))

dodge <- position_dodge(width = 0.68, preserve = "single")

# facet_grid with a single row: scales = "free_x" gives each panel its own categories and
# space = "free_x" makes panel width proportional to how many it has
make_fig <- function(hold, keys, stem, width) {
  lev <- unlist(map(PANEL[keys], "lev"))
  ttl <- map_chr(PANEL[keys], "title")
  d <- best %>% filter(holdout == hold, part %in% lev) %>%
    mutate(panel = factor(ttl[str_sub(part, 1, 2)], ttl),
           x = factor(LAB[part], XLEV),
           rung = factor(RUNG_LAB[rung], RUNG_LAB),
           mshape = factor(MLAB[model], MLAB),
           off = skill < FLOOR,
           y_pt = ifelse(off, HIDE, skill), y_tri = ifelse(off, FLOOR, HIDE),
           y_lab = ifelse(off, FLOOR - 0.055, HIDE),
           lab = ifelse(off, sprintf("%.2f", skill), ""))
  stopifnot(!any(is.na(d$panel)), !any(is.na(d$x)))

  anyoff <- any(d$off)
  # the ceiling follows the data to the next 0.05, so a refit that scores higher extends the
  # axis rather than clipping the bar
  TOP <- ceiling(max(d$skill) * 20) / 20
  g <- ggplot(d, aes(x, skill, colour = rung, group = rung, shape = mshape)) +
    (if (anyoff) annotate("rect", xmin = -Inf, xmax = Inf, ymin = GUT, ymax = FLOOR,
                          fill = "grey85", colour = NA)) +
    (if (anyoff) geom_hline(yintercept = FLOOR, colour = "grey70", linewidth = 0.3,
                            linetype = "13")) +
    # negative skill (worse than the observed mean) sits on a light grey ground
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0,
             fill = "#F2F0EF", colour = NA) +
    geom_hline(yintercept = 0, colour = "black", linewidth = 0.45) +
    geom_linerange(aes(ymin = 0, ymax = pmax(skill, FLOOR)), position = dodge,
                   linewidth = 1.1, show.legend = FALSE) +
    geom_point(aes(y = y_pt), size = PT, position = dodge) +
    geom_point(aes(y = y_tri), shape = 6, size = 1.5, position = dodge,
               show.legend = FALSE) +
    geom_text(aes(y = y_lab, label = lab), position = dodge, angle = 90, hjust = 1,
              size = 1.95, show.legend = FALSE) +
    facet_grid(. ~ panel, scales = "free_x", space = "free_x") +
    scale_colour_manual(values = COLS, name = NULL) +
    scale_shape_manual(values = setNames(as.integer(MSHAPE), MLAB), name = "Best model") +
    scale_y_continuous(breaks = seq(-1, 1, 0.1),
                       labels = function(z) sprintf("%.1f", z)) +
    coord_cartesian(ylim = c(if (anyoff) GUT else FLOOR, TOP)) +
    # the rung legend sits inside panel b, in the empty space above DBO 2 and DBO 3; the
    # model legend runs as one row beneath the panels
    guides(colour = guide_legend(override.aes = list(size = 3.4, shape = 16), order = 1,
                                 position = "inside", ncol = 1),
           shape  = guide_legend(override.aes = list(colour = "black", size = 2.6), order = 2,
                                 nrow = 1)) +
    labs(x = NULL, y = "Skill  (1 - SSE / SS)") +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          panel.border = element_rect(colour = "grey55", linewidth = 0.4),
          strip.background = element_blank(),
          strip.text = element_text(size = 9, face = "bold", hjust = 0, vjust = 1,
                                    lineheight = 0.95),
          axis.text.y = element_text(size = 8),
          axis.text.x = element_text(size = 8, colour = "grey15"),
          legend.position = "bottom",
          legend.position.inside = c(0.80, 0.97), legend.justification.inside = c(1, 1),
          legend.background = element_rect(fill = alpha("white", 0.9), colour = NA),
          legend.key.size = unit(3.8, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.text = element_text(size = 8), legend.title = element_text(size = 8.5))

  ggsave(sprintf("figures/%s.png", stem), g, width = width, height = 100,
         units = "mm", dpi = 300)
  ggsave(sprintf("figures/%s.pdf", stem), g, width = width, height = 100, units = "mm")
  cat(sprintf("saved -> figures/%s.png\n", stem))
}

make_fig("Train/test", c("ab", "tr", "st"), "fig2", 175)
cat("\n")

print(as.data.frame(best %>%
        transmute(holdout, rung, part, skill = round(skill, 3)) %>%
        pivot_wider(names_from = part, values_from = skill) %>%
        arrange(holdout, rung)), row.names = FALSE)
