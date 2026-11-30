# The level error: the one piece of the squared error that the main figure cannot show.
#
# Every component in figures/fig2.png is a deviation from a taxon's grand mean,
# so a model that is uniformly too low scores exactly as well as one that is not. The level
# itself is the fifth term of the same partition, and it is the bias:
#
#   SSE_total = n * bias^2 + SSE_abundance + SSE_global + SSE_regional + SSE_station
#
# That identity is asserted below, taxon by taxon, and holds to machine precision. Between this
# figure and the main one the whole of the squared error is therefore accounted for.
#
#   bias = mean(predicted) - mean(observed), in units of fourth-root biomass
#          negative = the model predicts less biomass than was observed
#
# PLOTTED AS PERCENT OF THE OBSERVED MEAN, so rungs with very different abundance levels sit
# on one scale:
#
#   bias % = 100 * (mean predicted - mean observed) / mean observed
#
# pooled over a rung's taxa as a ratio of sums (n-weighted bias over n-weighted observed
# mean), so a rare taxon with a near-zero mean cannot inflate it. Both means are on the
# fourth-root scale the models are fitted on.
#
# ALL FIVE MODELS ARE SHOWN, not the best one per cell as in the main figure. Bias has no
# "best" in the skill sense -- a model can be unbiased and useless -- so the figure reports
# the level error of each model class directly. Colour is the aggregation rung and the point
# shapes match the main figure's model shapes, so the two read together.
#
# Reads data/ladder_preds.rds. Nothing is refitted.
#
# TRAIN/TEST ONLY: 8 training years (2001, 2003-2007, 2011-2012), 7 test years (2013-2019).
#
# Output: figures/fig3.{png,pdf}

suppressMessages(library(tidyverse))




MIN_RESID_DF <- 15                     # the filter used by fit_ladder.R and plot_dbo_main.R
RUNG_LAB <- NULL; COLS <- NULL          # set below, once the predictions are read
# Goldfinch palette, as fig2
PAL <- c(family = "#E09A42", class = "#A26F30", total = "#68481F")
# labels carry the taxa that survive the filters and are therefore actually plotted, computed
# from the predictions rather than hard-coded, because a different boundary keeps a different
# set. Canonically 29 of 57 families and 6 of 8 classes.
rung_labels <- function(p, min_resid_df) {
  k <- p %>% filter(model == model[1]) %>% mutate(ry = paste(DBOreg, year)) %>%
    group_by(rung, taxon) %>%
    summarise(ok = n() - (n_distinct(stn) + n_distinct(ry)) >= min_resid_df, .groups = "drop") %>%
    group_by(rung) %>% summarise(n = sum(ok), .groups = "drop")
  setNames(sprintf("%s (%d)", c(family = "Family", class = "Class", total = "Total")[k$rung], k$n),
           k$rung)[c("family", "class", "total")]
}
MSHAPE <- c(rf_static = 15, rf_dynamic = 16, rf_svc = 17,
            gam_static = 18, gam_dynamic = 8)
MLAB   <- c(rf_static = "RF static", rf_dynamic = "RF dynamic", rf_svc = "RF decomposed",
            gam_static = "GAM static", gam_dynamic = "GAM dynamic")
PT <- 3.6

p <- readRDS("data/ladder_preds.rds") %>% mutate(ry = paste(DBOreg, year))
RUNG_LAB <- rung_labels(p, MIN_RESID_DF)
COLS <- setNames(as.character(PAL[names(RUNG_LAB)]), RUNG_LAB)

# bias and the four component errors, for one taxon under one model
pieces <- function(t) {
  e <- t$y - t$p; n <- length(e)
  f1 <- fitted(lm(e ~ factor(t$stn)))
  f2 <- fitted(lm(e ~ factor(t$stn) + factor(t$year)))
  f3 <- fitted(lm(e ~ factor(t$stn) + factor(t$year) + factor(t$ry)))
  tibble(taxon = t$taxon[1], n = n,
         bias = mean(t$p) - mean(t$y), obs = mean(t$y),
         sse_tot = sum(e^2), sse_bias = n * mean(e)^2,
         sse_ab = sum((f1 - mean(e))^2), sse_g = sum((f2 - f1)^2),
         sse_r = sum((f3 - f2)^2), sse_s = sum((e - f3)^2))
}

res <- p %>% group_split(rung, model) %>% map_dfr(function(x) {
  r <- x %>% group_split(taxon) %>% map_dfr(function(t) {
    if (nrow(t) - (n_distinct(t$stn) + n_distinct(t$ry)) < MIN_RESID_DF) return(NULL)
    pieces(t) })
  mutate(r, rung = x$rung[1], model = x$model[1])
})

# the five pieces must reconstitute the total squared error
stopifnot(max(abs(res$sse_tot - (res$sse_bias + res$sse_ab + res$sse_g +
                                 res$sse_r + res$sse_s))) < 1e-8)
cat("five-way identity holds for all", nrow(res), "taxon-model combinations\n\n")

# pooled across taxa, weighting each by the observations it contributes
pool <- res %>% group_by(rung, model) %>%
  summarise(bias = sum(n * bias) / sum(n), obs = sum(n * obs) / sum(n),
            share = 100 * sum(sse_bias) / sum(sse_tot), .groups = "drop") %>%
  mutate(pct = 100 * bias / obs,
         rung_f = factor(RUNG_LAB[rung], RUNG_LAB),
         x = factor(MLAB[model], MLAB))

# the axis follows the data out to the next 5%, always including zero
LO <- min(0, floor(min(pool$pct) / 5) * 5)
HI <- max(0, ceiling(max(pool$pct) / 5) * 5)

dodge <- position_dodge(width = 0.68, preserve = "single")
g <- ggplot(pool, aes(x, pct, colour = rung_f, group = rung_f, shape = x)) +
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.45) +
  geom_linerange(aes(ymin = 0, ymax = pct), position = dodge, linewidth = 1.1,
                 show.legend = FALSE) +
  geom_point(size = PT, position = dodge, show.legend = c(colour = TRUE, shape = FALSE)) +
  scale_colour_manual(values = COLS, name = NULL) +
  scale_shape_manual(values = setNames(as.integer(MSHAPE), MLAB), guide = "none") +
  scale_y_continuous(breaks = seq(-100, 100, 5),
                     labels = function(z) ifelse(z == 0, "0%", sprintf("%+.0f%%", z))) +
  coord_cartesian(ylim = c(LO, HI)) +
  # the rung legend sits inside the panel, top left, where every bar points down
  guides(colour = guide_legend(override.aes = list(size = 3.4, shape = 16),
                               position = "inside", ncol = 1)) +
  labs(x = NULL, y = "Bias") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.border = element_rect(colour = "grey55", linewidth = 0.4),
        axis.text.x = element_text(size = 8.5, colour = "grey15"),
        axis.text.y = element_text(size = 8),
        legend.position.inside = c(0.015, 0.97), legend.justification.inside = c(0, 1),
        legend.background = element_rect(fill = alpha("white", 0.9), colour = NA),
        legend.key.size = unit(3.8, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.text = element_text(size = 8))

ggsave("figures/fig3.png", g, width = 160, height = 90, units = "mm", dpi = 300)
ggsave("figures/fig3.pdf", g, width = 160, height = 90, units = "mm")
cat("saved -> figures/fig3.png\n\n")

cat("bias and the share of total squared error it carries\n")
print(as.data.frame(pool %>%
  transmute(rung, model, mean_obs = round(obs, 3), bias = round(bias, 3),
            `bias_%_of_mean` = round(pct, 1), `bias_%_of_SSE` = round(share, 1)) %>%
  arrange(match(rung, names(RUNG_LAB)), match(model, names(MLAB)))), row.names = FALSE)

cat("\nper-taxon bias, by rung\n")
print(as.data.frame(res %>% group_by(rung) %>%
  summarise(taxa = n_distinct(taxon), min = round(min(bias), 3),
            median = round(median(bias), 3), max = round(max(bias), 3),
            .groups = "drop") %>%
  arrange(match(rung, names(RUNG_LAB)))), row.names = FALSE)
