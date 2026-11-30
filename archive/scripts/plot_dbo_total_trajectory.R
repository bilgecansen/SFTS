# Full observed and predicted trajectory of TOTAL biomass, across both blocks of the
# train/test split, network-wide and within each DBO region.
#
# THE MODEL is the canonical DYNAMIC one: Depth plus the 11 environmental variables as
# raw spatiotemporal values, with no decomposition and no coordinates, fitted to
# fourth-root total biomass on the training block. Set MODEL below to switch to the
# decomposed + Lat/Long or static specifications.
#
# THE TWO HALVES OF THE PREDICTED LINE ARE NOT THE SAME KIND OF QUANTITY, and the dashed
# rule marks the boundary.
#   2001-2012 (training)  out-of-bag predictions. Each tree predicts only the observations
#                         it did not see, so this is the model's honest performance on the
#                         period it was fitted to -- not an in-sample fit, which would be
#                         near-perfect and would say nothing.
#   2013-2019 (test)      ordinary predictions for a block the model never saw.
#
# The point of showing both is the level. Total biomass changed sharply between the blocks:
# DBO 3 went from 29.8 to 84.9 g C (2.85x), DBO 1 fell to 0.75x and DBO 2 to 0.58x. The
# predicted line tracks the observations through the training years and then fails to
# follow them across the boundary, which is the result rather than a defect of the fit --
# no model fitted to 2001-2012 can anticipate a tripling in DBO 3.
#
# TWO ROWS.
#   Top     the mean by year, over the network and within each region -- the trajectory in
#           the ordinary sense.
#   Bottom  the decomposed trajectory components: the global-trajectory component in the
#           network panel (the year effect after station levels) and the regional-
#           trajectory component in each region panel (that band's departure from it).
#
# The decomposition is applied WITHIN EACH BLOCK, exactly as the canonical analysis does,
# so the bottom-row skills over the test years reproduce the ladder figures. Decomposing
# jointly across both blocks instead would fold the change in level between them into the
# temporal components and swamp them -- the test-period component skill drops from about
# +0.2 to about -15 for DBO 3 if that is done. The consequence of per-block decomposition
# is that each half is centred on its own mean, so the two halves of the component series
# are not on a common baseline and the boundary is a break, not a step to be read.
#
# 2008-2010 were not sampled. Those years are carried as missing so the line breaks rather
# than interpolating across a three-year gap.
#
# Panel annotations give the skill of the series drawn in that panel, over the TEST years.
#
# TWO SCALES. Fitted on the fourth root; the second figure raises both observations and
# predictions to the fourth power to show grams carbon. Back-transforming is not an
# unbiased prediction of an untransformed mean, so the raw figure is for reading shape.
#
# Not one of the canonical figures.
#
# Output: figures/dbo_total_trajectory.{png,pdf}       fourth-root scale
#         figures/dbo_total_trajectory_raw.{png,pdf}   grams carbon

suppressMessages({ library(tidyverse); library(ranger); library(patchwork) })

set.seed(1)
NTREE <- 2000
OBS <- "grey15"; PRD <- "#DD9100"
base <- c("Temp", "Salinity", "integchla", "sedchla", "Ammonia", "Phosphate",
          "NiTriTra", "Silicate", "phigte5", "TOC", "cn")
comps <- c("spatial", "global", "regional", "residual")

env <- readRDS("data/decomp_dbo_traintest.rds") %>% select(-DBOreg)  # region comes from tot
tot <- readRDS("data/dbo_resp_total.rds")

MODEL <- "dynamic"                      # "dynamic", "svc" or "static"
TERMS <- switch(MODEL,
  dynamic = c("Depth", base),
  svc     = c("Depth", "Latitude", "Longitude",
              as.vector(t(outer(base, comps, paste, sep = "_")))),
  static  = c("Depth", paste0(base, "_spatial")))
MODEL_LAB <- c(dynamic = "dynamic", svc = "decomposed + Lat/Long",
               static = "static")[[MODEL]]
d <- inner_join(tot, env, by = c("StationNme", "DataYear")) %>%
  transmute(stn = StationNme, reg = DBOreg, year = DataYear, set,
            y = biomass^0.25, across(all_of(TERMS)))
stopifnot(nrow(d) == nrow(tot), !anyNA(d))

tr <- filter(d, set == "train"); te <- filter(d, set == "test")
m <- ranger(as.formula(paste("y ~", paste(TERMS, collapse = " + "))),
            data = tr, num.trees = NTREE, seed = 1, num.threads = 0)

p0 <- bind_rows(
  mutate(tr, p = m$predictions),                                   # out-of-bag
  mutate(te, p = as.numeric(predict(m, data = as.data.frame(te))$predictions))) %>%
  mutate(ry = paste(reg, year))

BOUND <- (max(tr$year) + min(te$year)) / 2
cat(sprintf("%d predictors | train %d station-years (%s) | test %d (%s) | break at %.1f\n",
            length(TERMS), nrow(tr), paste(range(tr$year), collapse = "-"),
            nrow(te), paste(range(te$year), collapse = "-"), BOUND))
cat(sprintf("level error, predicted - observed (fourth root)\n  train %s\n  test  %s\n\n",
    paste(sprintf("DBO %s %+.2f", sort(unique(tr$reg)),
                  tapply(p0$p[p0$set=="train"] - p0$y[p0$set=="train"],
                         p0$reg[p0$set=="train"], mean)), collapse = "  "),
    paste(sprintf("DBO %s %+.2f", sort(unique(te$reg)),
                  tapply(p0$p[p0$set=="test"] - p0$y[p0$set=="test"],
                         p0$reg[p0$set=="test"], mean)), collapse = "  ")))

comp <- function(v, stn, yr, ry) {
  f1 <- fitted(lm(v ~ factor(stn)))
  f2 <- fitted(lm(v ~ factor(stn) + factor(yr)))
  f3 <- fitted(lm(v ~ factor(stn) + factor(yr) + factor(ry)))
  list(global = f2 - f1, regional = f3 - f2)
}

make_fig <- function(raw_scale) {
  p <- p0
  if (raw_scale) p <- mutate(p, y = y^4, p = p^4)
  ylab <- if (raw_scale) "Total biomass (g C)" else "Fourth-root total biomass"
  stem <- if (raw_scale) "dbo_total_trajectory_raw" else "dbo_total_trajectory"

  # per block, as the canonical analysis does
  cc <- p %>% group_split(set) %>% map_dfr(function(b) {
    a <- comp(b$y, b$stn, b$year, b$ry); e <- comp(b$p, b$stn, b$year, b$ry)
    tibble(reg = b$reg, year = b$year, set = b$set,
           og = a$global, pg = e$global, orr = a$regional, prr = e$regional) })

  raw <- bind_rows(
    p %>% group_by(year, set) %>%
      summarise(Observed = mean(y), Predicted = mean(p), .groups = "drop") %>%
      mutate(panel = "Network"),
    p %>% group_by(panel = paste("DBO", reg), year, set) %>%
      summarise(Observed = mean(y), Predicted = mean(p), .groups = "drop"))

  # the component is constant within a year (or region-year) only on a complete grid, so
  # average rather than de-duplicate
  cmp <- bind_rows(
    cc %>% group_by(year, set) %>%
      summarise(Observed = mean(og), Predicted = mean(pg), .groups = "drop") %>%
      mutate(panel = "Network"),
    cc %>% group_by(panel = paste("DBO", reg), year, set) %>%
      summarise(Observed = mean(orr), Predicted = mean(prr), .groups = "drop"))

  prep <- function(x) x %>%
    mutate(panel = factor(panel, c("Network", "DBO 1", "DBO 2", "DBO 3"))) %>%
    complete(panel, year = min(p$year):max(p$year))
  raw <- prep(raw); cmp <- prep(cmp)

  sk <- function(x) x %>% filter(set == "test") %>% group_by(panel) %>%
    summarise(skill = 1 - sum((Observed - Predicted)^2)/sum((Observed - mean(Observed))^2),
              r = cor(Observed, Predicted), .groups = "drop") %>%
    mutate(lab = sprintf("skill %+.2f", skill))
  s1 <- sk(raw); s2 <- sk(cmp)

  cat(sprintf("=== %s, test years ===\n", if (raw_scale) "RAW (g C)" else "FOURTH ROOT"))
  print(as.data.frame(bind_rows(mutate(s1, row = "mean"), mutate(s2, row = "component")) %>%
          transmute(row, panel, skill = round(skill, 2), r = round(r, 3))), row.names = FALSE)
  cat("\n")

  one <- function(x, sk, ylb, strips, zero) {
    g <- ggplot(pivot_longer(x, c(Observed, Predicted), names_to = "series",
                             values_to = "v"),
                aes(year, v, colour = series))
    if (zero) g <- g + geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3)
    g + geom_vline(xintercept = BOUND, linetype = "22", colour = "grey45",
                   linewidth = 0.4) +
      geom_line(linewidth = 0.8, na.rm = TRUE) + geom_point(size = 1.7, na.rm = TRUE) +
      geom_text(data = sk, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
                hjust = -0.1, vjust = 1.5, size = 2.8, colour = "grey25") +
      facet_wrap(~ panel, nrow = 1, scales = "free_y") +
      scale_colour_manual(values = c(Observed = OBS, Predicted = PRD), name = NULL) +
      scale_x_continuous(breaks = seq(2002, 2018, 4)) +
      labs(x = NULL, y = ylb) +
      theme_bw(base_size = 10) +
      theme(panel.grid.minor = element_blank(),
            strip.background = element_rect(fill = "grey95", colour = "grey80"),
            strip.text = if (strips) element_text() else element_blank(),
            legend.position = "bottom")
  }

  g <- one(raw, s1, ylab, TRUE, FALSE) / one(cmp, s2, "Trajectory component", FALSE, TRUE) +
    plot_layout(guides = "collect") +
    plot_annotation(title = sprintf(
      "Total biomass, %s model, across the train/test boundary", MODEL_LAB),
      theme = theme(plot.title = element_text(size = 11))) &
    theme(legend.position = "bottom")

  ggsave(sprintf("figures/%s.png", stem), g, width = 190, height = 135,
         units = "mm", dpi = 300)
  ggsave(sprintf("figures/%s.pdf", stem), g, width = 190, height = 135, units = "mm")
  cat(sprintf("saved -> figures/%s.png\n\n", stem))
}

make_fig(FALSE)
make_fig(TRUE)
