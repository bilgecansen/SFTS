# Paper figures 1-5 and supplementary figures S1-S4, all in one script.
#
#   fig1   study area map                                  (formerly scripts/plot_dbo_map.R)
#   fig2   skill by decomposition part, best model         (formerly scripts/plot_dbo_main.R)
#   fig3   abundance distribution, observed vs predicted   (total biomass, family richness)
#   fig4   trajectory predictions, best model per panel    (family richness Global; total
#                                                           biomass DBO 1 and DBO 2)
#   fig5   community turnover predictions (GDM), 3 x 3     (formerly scripts/plot_gdm_dbo.R)
#   figS1  bias, percent of the observed mean (supplementary; formerly scripts/plot_dbo_bias.R)
#   figS2  total biomass, skill of all five models per fig2 cell (supplementary)
#   figS3  SHAP attribution of RF dynamic's skill, total biomass (supplementary)
#   figS4  SHAP attribution of RF dynamic's skill, family richness (supplementary)
#
# 2026-12-01: figures renumbered. The bias figure became supplementary figS1. The former fig5
# (total biomass trajectories) and fig6 (family richness) were merged into fig4, and the former
# fig7 and fig8 (GDM spatial and temporal) into fig5.
#
# SHAP attribution and the post-hoc calibrated models were removed from the analysis on
# 2026-11-30. Their code is in archive/scripts (plot_dyn_shap.R, plot_dyn_trajectory.R,
# plot_richness_shap_calibrated.R) and their figures in archive/figures.
#
# Run from the project root. With no arguments every figure is drawn; arguments pick a subset:
#   Rscript scripts/08_plot_figures.R          # all six
#   Rscript scripts/08_plot_figures.R 2 S1     # fig2 and figS1 only
#
# Each figure runs in its own local() scope, so no name leaks from one section to the next.
# NOTHING IS FITTED HERE. Inputs are data/dbo_env.csv (fig1) and the results written by scripts
# 02-07: the test-block predictions and skill of each response, the RF dynamic SHAP values of
# total biomass and richness, the randomization test, and the GDM pair predictions.
#
# Goldfinch palette throughout: the gold ramp #E09A42 / #A26F30 / #68481F (CIE L* 69/51/33),
# off-white #F2F0EF, brown #977F5C, black ink. Family richness, a different response from the
# biomass rungs, is drawn in black where it shares a figure with them.

suppressMessages({ library(tidyverse); library(sf); library(rnaturalearth); library(patchwork) })

args <- commandArgs(trailingOnly = TRUE)
ALL <- c("1", "2", "3", "4", "5", "S1", "S2", "S3", "S4")
FIGS <- if (length(args)) toupper(sub("^fig", "", args, ignore.case = TRUE)) else ALL
if (!all(FIGS %in% ALL)) stop("figures must be among 1-5 and S1-S4")
want <- function(...) any(as.character(c(...)) %in% FIGS)

# test-block predictions and skill of the four single-response scripts, stacked in their order
RESPONSES <- c("family_biomass", "class_biomass", "total_biomass", "alpha_richness")
read_preds <- function() map_dfr(RESPONSES, ~ readRDS(sprintf("data/%s_preds.rds", .x)))
read_skill <- function() map_dfr(RESPONSES, ~ readRDS(sprintf("data/%s_skill.rds", .x)))

# ==============================================================================================
# fig1  Study area map
# ==============================================================================================
#
# Study area: the 16 DBO stations and the three sampling regions.
#
# Station positions are the mean of every grab taken there (grabs at one station scatter over a
# few hundred metres), so one point per station.
#
#   DBO 1  SLIP  northern Bering, the St Lawrence Island polynya band
#   DBO 2  UTBS  Chirikov Basin, south of Bering Strait
#   DBO 3  UTN   Chukchi Sea, north of Bering Strait
#
# Projected to Alaska Albers (EPSG:3338) so the transect is not sheared across its 6 degrees of
# latitude. Coastline is Natural Earth medium scale, cropped in lon/lat BEFORE reprojection --
# reprojecting the whole world first produces polygon artefacts at high latitude -- and cropped
# well OUTSIDE the plotted extent so no crop edge is ever visible inside the panel.
#
# The north arrow is true north at its own anchor point, obtained by projecting a point half a
# degree due north of it: in Albers, north is only straight up along the central meridian.
#
# Output: figures/fig1.{png,pdf}

if (want(1)) invisible(local({
  sf_use_s2(FALSE)

  # Goldfinch palette, as fig2: the regions take the gold ramp south to north (CIE L* 69/51/33);
  # sea is the palette's off-white, land its brown at 40% flattened onto white, ink is black.
  COLR <- c("DBO 1" = "#E09A42", "DBO 2" = "#A26F30", "DBO 3" = "#68481F")
  SEA <- "#F2F0EF"; LAND <- "#D5CCBE"; BROWN <- "#977F5C"
  CRS_AA <- 3338

  stn <- read_csv("data/dbo_env.csv", show_col_types = FALSE) %>%
    group_by(StationNme, DBOreg) %>%
    summarise(Latitude = mean(Latitude), Longitude = mean(Longitude), .groups = "drop") %>%
    mutate(region = paste("DBO", DBOreg))
  stopifnot(nrow(stn) == 16)

  ll <- function(lon, lat) st_as_sf(tibble(lon = lon, lat = lat), coords = c("lon", "lat"),
                                    crs = 4326) %>% st_transform(CRS_AA)
  xy <- function(x) as.data.frame(st_coordinates(x))

  pts  <- st_as_sf(stn, coords = c("Longitude", "Latitude"), crs = 4326) %>% st_transform(CRS_AA)
  # The Chukotka peninsula straddles the dateline -- its eastern tip is near 170 W but the body of
  # it lies at POSITIVE longitudes -- so any longitude crop amputates it and the closed polygon
  # reads as an island. Crop on LATITUDE only, which is dateline-safe.
  #
  # Even then the crop box has edges at +/-180 and the polygon OUTLINE is drawn along them,
  # leaving a diagonal seam across the Chukotka landmass in Albers. So the polygon supplies the
  # FILL ONLY (colour = NA) and the outline comes from the coastline linework, which has no such
  # edge: cutting a line at the dateline simply ends it, it does not draw anything.
  land <- ne_countries(scale = "medium", returnclass = "sf") %>%
    st_crop(st_bbox(c(xmin = -180, xmax = 180, ymin = 0, ymax = 89.5), crs = 4326)) %>%
    st_transform(CRS_AA)
  coast <- ne_coastline(scale = "medium", returnclass = "sf") %>% st_transform(CRS_AA)

  bb  <- as.numeric(st_bbox(pts))
  lim <- c(bb[1] - 70e3, bb[3] + 150e3, bb[2] - 95e3, bb[4] + 95e3)

  hull <- pts %>% group_by(region) %>% summarise(do_union = TRUE) %>%
    st_convex_hull() %>% st_buffer(20e3)

  lab <- bind_cols(tibble(txt = c("ALASKA", "CHUKOTKA", "St Lawrence I."),
                          face = c("bold", "bold", "italic")),
                   xy(ll(c(-165.3, -174.0, -170.3), c(64.9, 65.6, 63.4))))

  # The three regions are named on the map instead of in a legend, in their own colour. Each
  # label sits the SAME distance from its hull's edge: the hull is buffered by LAB_GAP and the
  # point on that buffer furthest along the chosen direction is taken, which is exactly LAB_GAP
  # from the boundary regardless of how big or oddly shaped the hull is.
  LAB_GAP <- 42e3
  DIRS <- list(`DBO 1` = c(1, -0.5), `DBO 2` = c(0.9, -1), `DBO 3` = c(1, -0.55))
  lab_pos <- function(h, u) {
    u  <- u / sqrt(sum(u^2))
    cn <- st_coordinates(st_centroid(st_geometry(h)))[1, 1:2]
    co <- st_coordinates(st_boundary(st_buffer(st_geometry(h), LAB_GAP)))[, 1:2]
    co[which.max((co[, 1] - cn[1]) * u[1] + (co[, 2] - cn[2]) * u[2]), ]
  }
  reg <- map_dfr(names(COLR), function(r) {
    v <- lab_pos(filter(hull, region == r), DIRS[[r]])
    tibble(region = r, X = v[1], Y = v[2]) })

  # Scale bar, anchored by panel fraction. Coordinates are Albers metres, so a bar of a given
  # length in metres is true at the projection's standard parallels and near enough elsewhere
  # over an 835 km frame.
  SB_KM <- 200
  sb_x <- lim[1] + 0.48 * diff(lim[1:2]); sb_y <- lim[3] + 0.035 * diff(lim[3:4])
  sb_t <- diff(lim[3:4]) * 0.012                      # tick half-height

  g <- ggplot() +
    geom_sf(data = land,  fill = LAND, colour = NA) +
    geom_sf(data = coast, colour = BROWN, linewidth = 0.25) +
    # a light fill plus a thin outline in the region's colour: the darker ramp steps at a fill
    # alone come out the same tan as the land and read as islands
    geom_sf(data = hull, aes(fill = region, colour = region), alpha = 0.10, linewidth = 0.4,
            show.legend = FALSE) +
    geom_sf(data = pts, aes(colour = region), size = 3) +
    geom_text(data = lab, aes(X, Y, label = txt, fontface = face), size = 2.9, colour = "#6E5D45") +
    geom_text(data = reg, aes(X, Y, label = region, colour = region), size = 3.6,
              fontface = 2, show.legend = FALSE) +
    ggrepel::geom_text_repel(data = bind_cols(stn, xy(pts)),
                             aes(X, Y, label = StationNme), size = 2.5, colour = "black",
                             # sea-coloured halo, so hull outlines break around the text
                             bg.colour = SEA, bg.r = 0.18,
                             max.overlaps = Inf, seed = 1, point.padding = 0.35,
                             box.padding = 0.4, min.segment.length = 0.15,
                             segment.colour = BROWN, segment.size = 0.3) +
    annotate("segment", x = sb_x, xend = sb_x + SB_KM * 1e3, y = sb_y, yend = sb_y,
             colour = "black", linewidth = 0.7) +
    annotate("segment", x = c(sb_x, sb_x + SB_KM * 1e3), xend = c(sb_x, sb_x + SB_KM * 1e3),
             y = sb_y - sb_t, yend = sb_y + sb_t, colour = "black", linewidth = 0.7) +
    annotate("text", x = sb_x + SB_KM * 1e3 / 2, y = sb_y, label = paste(SB_KM, "km"),
             vjust = -0.7, size = 3, colour = "black") +
    coord_sf(xlim = lim[1:2], ylim = lim[3:4], expand = FALSE) +
    # 180 is omitted deliberately: in Albers that meridian cuts diagonally across the upper
    # left of the panel and reads as a seam through the Chukotka landmass
    scale_x_continuous(breaks = seq(-176, -164, 4)) +
    scale_y_continuous(breaks = seq(60, 70, 2)) +
    scale_colour_manual(values = COLR, name = NULL) +
    scale_fill_manual(values = COLR, guide = "none") +
    labs(x = NULL, y = NULL) +
    theme_bw(base_size = 10) +
    theme(panel.grid = element_line(colour = "#E2DDD7", linewidth = 0.25),
          panel.background = element_rect(fill = SEA),
          axis.text = element_text(size = 8, colour = "grey30"),
          legend.position = "none",
          plot.margin = margin(2, 3, 2, 2))

  # ---- locator inset: the same projection, five times the extent, with the main panel boxed ---
  ctr <- c(mean(lim[1:2]), mean(lim[3:4])); Z <- 9
  ilim <- c(ctr[1] + c(-1, 1) * Z * diff(lim[1:2]) / 2,
            ctr[2] + c(-1, 1) * Z * diff(lim[3:4]) / 2)
  box <- st_as_sfc(st_bbox(c(xmin = lim[1], xmax = lim[2], ymin = lim[3], ymax = lim[4]),
                           crs = CRS_AA))

  ins <- ggplot() +
    geom_sf(data = land,  fill = LAND, colour = NA) +
    geom_sf(data = coast, colour = BROWN, linewidth = 0.15) +
    geom_sf(data = box, fill = NA, colour = "grey15", linewidth = 0.5) +
    coord_sf(xlim = ilim[1:2], ylim = ilim[3:4], expand = FALSE) +
    theme_void() +
    theme(panel.background = element_rect(fill = SEA, colour = NA),
          panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.7),
          plot.margin = margin(0, 0, 0, 0))

  g <- g + inset_element(ins, left = 0.004, bottom = 0.70, right = 0.304, top = 0.996,
                         align_to = "panel")

  ggsave("figures/fig1.png", g, width = 138, height = 145, units = "mm", dpi = 300)
  ggsave("figures/fig1.pdf", g, width = 138, height = 145, units = "mm")
  cat(sprintf("saved -> figures/fig1.png   extent %.0f x %.0f km\n",
              diff(lim[1:2])/1e3, diff(lim[3:4])/1e3))
}))

# ==============================================================================================
# fig2  Skill by decomposition part, best model per cell
# ==============================================================================================
#
# Main figure for the manuscript.
#
# For each cell -- one component, one region or aggregate, one series -- this reports the skill
# of the BEST-PERFORMING model among the five fitted by scripts 02-05: three random
# forests (static, dynamic, decomposed + Lat/Long) and two hierarchical GAMs (static, dynamic).
# Which model wins varies by cell, is not shown on the figure, and is printed to the console.
#
# FOUR SERIES: the three biomass rungs (family / class / total) and family richness. Richness
# is a different response, not a fourth aggregation rung, so it takes black, off the gold ramp:
# the palette's brown (#977F5C, L* 55) sits too close to the class rung (#A26F30, L* 51) to be
# told apart at point size.
#
# TWO ENCODINGS ON EACH POINT. Colour is the series; SHAPE is the model that won that cell, so
# the reader can see at a glance which model class carries which part of the decomposition
# without the numbers being split across figures.
#
# NO OFF-SCALE CUT-OFF. Every point is drawn at its true value. The axis runs from -0.15, or the
# next 0.05 below the lowest cell if that is lower, to the next 0.05 above the highest.
#
# Reads the test-block predictions of scripts 02-05 -- nothing is refitted, those predictions
# repartitioned.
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
# not. That piece is figures/figS1.png, and the two together account for the whole of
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
# SIGNIFICANCE. Each cell's value was tested by scripts/07_randomization_test.R against its
# winning model refitted on training data with the response shuffled (1000 shuffles). Cells with
# p < 0.05 are drawn at full strength, the rest faded. The fading has no legend; the caption
# explains it. The test's winners are asserted equal to the winners computed here.
#
# Output: figures/fig2.{png,pdf}

if (want(2)) invisible(local({
  MIN_RESID_DF <- 15
  HOLD <- "Train/test"
  # Counts are the taxa that survive the prevalence and residual-df filters and are therefore
  # actually plotted, computed from the predictions rather than hard-coded, because a different
  # train/test boundary keeps a different set. Canonically 29 of 57 families and 6 of 8 classes.
  RUNG_LAB <- NULL; COLS <- NULL          # set below, once the predictions are read
  # Palette from the Goldfinch painting: one gold ramp, gold darkened toward black in sRGB to
  # CIE lightness 69 / 51 / 33, and black for richness. The off-white (#F2F0EF) grounds
  # negative skill.
  PAL <- c(family = "#E09A42", class = "#A26F30", total = "#68481F", richness = "#000000")
  RUNGS <- names(PAL)
  rung_labels <- function(p, min_resid_df) {
    k <- p %>% filter(model == model[1]) %>% mutate(ry = paste(DBOreg, year)) %>%
      group_by(rung, taxon) %>%
      summarise(ok = n() - (n_distinct(stn) + n_distinct(ry)) >= min_resid_df, .groups = "drop") %>%
      group_by(rung) %>% summarise(n = sum(ok), .groups = "drop")
    out <- setNames(sprintf("%s (%d)", c(family = "Family", class = "Class", total = "Total",
                                         richness = "Richness")[k$rung], k$n), k$rung)[RUNGS]
    out["richness"] <- "Family richness"   # one series, a count of families: no taxon count
    out
  }
  PT <- 3.6; FLOOR <- -0.15
  # shape = the model that won that cell. Filled shapes only, so colour still reads as the series.
  MSHAPE <- c(rf_static = 15, rf_dynamic = 16, rf_svc = 17,
              gam_static = 18, gam_dynamic = 8)
  MLAB   <- c(rf_static = "RF static", rf_dynamic = "RF dynamic", rf_svc = "RF decomposed",
              gam_static = "GAM static", gam_dynamic = "GAM dynamic")

  p <- read_preds() %>%
    filter(holdout %in% HOLD) %>% mutate(ry = paste(DBOreg, year))
  stopifnot(setequal(unique(p$rung), RUNGS))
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
  old <- read_skill()
  chk <- function(rg, pre, comp) {
    a <- acc %>% filter(rung == rg, holdout == "Train/test", model == "rf_svc",
                        str_starts(part, pre)) %>%
      summarise(s = 1 - sum(SSE) / sum(SS_obs)) %>% pull(s)
    b <- old %>% filter(rung == rg, holdout == "Train/test", model == "rf_svc",
                        component == comp) %>% pull(skill)
    cat(sprintf("  %-8s %-10s recombined %+.3f vs canonical %+.3f\n", rg, comp, a, b))
    stopifnot(abs(a - b) < 0.005)
  }
  cat("train-test / decomposed + Lat/Long forest:\n")
  for (rg in c("family", "richness")) {
    chk(rg, "ab", "abundance"); chk(rg, "tr_g", "global"); chk(rg, "tr_[123]", "regional")
    chk(rg, "st", "station")
  }

  # ---- best model per cell ---------------------------------------------------------------
  best <- acc %>% group_by(rung, holdout, part) %>%
    slice_max(skill, n = 1, with_ties = FALSE) %>% ungroup()

  # randomization test (07): same cells, same winners
  rt <- readRDS("data/randomization_test.rds")
  best <- best %>% left_join(select(rt, rung, part, rt_model = model, p), by = c("rung", "part"))
  stopifnot(!anyNA(best$p), all(best$model == best$rt_model))
  SIGLAB <- c("p < 0.05", "not significant")
  best <- best %>% mutate(sig = factor(ifelse(p < 0.05, SIGLAB[1], SIGLAB[2]), SIGLAB))

  svc <- acc %>% filter(model == "rf_svc") %>% select(rung, holdout, part, svc = skill)
  gain <- left_join(best, svc, by = c("rung", "holdout", "part")) %>% mutate(d = skill - svc)
  cat(sprintf("\nbest model beats decomposed + Lat/Long by a median of %+.3f (max %+.3f)\n",
              median(gain$d), max(gain$d)))
  cat("\nwhich model wins, by cell\n")
  print(as.data.frame(best %>% count(rung, model) %>%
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
             mshape = factor(MLAB[model], MLAB))
    stopifnot(!any(is.na(d$panel)), !any(is.na(d$x)), !any(is.na(d$rung)))

    # the axis follows the data to the next 0.05 at both ends, never above -0.15 at the bottom
    TOP <- ceiling(max(d$skill) * 20) / 20
    BOT <- min(FLOOR, floor(min(d$skill) * 20) / 20)
    g <- ggplot(d, aes(x, skill, colour = rung, group = rung, shape = mshape, alpha = sig)) +
      # negative skill (worse than the observed mean) sits on a light grey ground
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0,
               fill = "#F2F0EF", colour = NA) +
      geom_hline(yintercept = 0, colour = "black", linewidth = 0.45) +
      geom_linerange(aes(ymin = 0, ymax = skill), position = dodge,
                     linewidth = 1.1, show.legend = FALSE) +
      geom_point(size = PT, position = dodge) +
      facet_grid(. ~ panel, scales = "free_x", space = "free_x") +
      scale_colour_manual(values = COLS, name = NULL) +
      scale_shape_manual(values = setNames(as.integer(MSHAPE), MLAB), name = "Best model") +
      scale_alpha_manual(values = setNames(c(1, 0.28), SIGLAB), name = "Randomization test",
                         drop = FALSE) +
      scale_y_continuous(breaks = seq(-1, 1, 0.1),
                         labels = function(z) sprintf("%.1f", z)) +
      coord_cartesian(ylim = c(BOT, TOP)) +
      # the series legend sits inside panel b, in the empty space above DBO 2 and DBO 3; the
      # model legend runs as one row beneath the panels
      guides(colour = guide_legend(override.aes = list(size = 3.4, shape = 16), order = 1,
                                   position = "inside", ncol = 1),
             shape  = guide_legend(override.aes = list(colour = "black", size = 2.6, alpha = 1),
                                   order = 2, nrow = 1),
             alpha  = "none") +
      labs(x = NULL, y = "Skill  (1 - SSE / SS)") +
      theme_bw(base_size = 10) +
      theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
            panel.border = element_rect(colour = "grey55", linewidth = 0.4),
            strip.background = element_blank(),
            strip.text = element_text(size = 9, face = "bold", hjust = 0, vjust = 1,
                                      lineheight = 0.95),
            axis.text.y = element_text(size = 8),
            axis.text.x = element_text(size = 8, colour = "grey15"),
            legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.6, "mm"),
            legend.position.inside = c(0.80, 0.97), legend.justification.inside = c(1, 1),
            legend.background = element_rect(fill = alpha("white", 0.9), colour = NA),
            legend.key.size = unit(3.8, "mm"), legend.margin = margin(0, 0, 0, 0),
            legend.text = element_text(size = 8), legend.title = element_text(size = 8.5))

    ggsave(sprintf("figures/%s.png", stem), g, width = width, height = 105,
           units = "mm", dpi = 300)
    ggsave(sprintf("figures/%s.pdf", stem), g, width = width, height = 105, units = "mm")
    cat(sprintf("saved -> figures/%s.png\n", stem))
  }

  make_fig("Train/test", c("ab", "tr", "st"), "fig2", 175)
  cat("\n")

  print(as.data.frame(best %>%
          transmute(rung = factor(rung, RUNGS), part, skill = round(skill, 3)) %>%
          arrange(rung) %>%
          pivot_wider(id_cols = rung, names_from = part, values_from = skill)), row.names = FALSE)
  cat("\nrandomization test p:\n")
  print(as.data.frame(best %>%
          transmute(rung = factor(rung, RUNGS), part, p = round(p, 3)) %>%
          arrange(rung) %>%
          pivot_wider(id_cols = rung, names_from = part, values_from = p)), row.names = FALSE)
}))

# ==============================================================================================
# figS1  Bias, percent of the observed mean (supplementary)
# ==============================================================================================
#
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
#   bias = mean(predicted) - mean(observed), on the scale the model is fitted on
#          negative = the model predicts less than was observed
#
# PLOTTED AS PERCENT OF THE OBSERVED MEAN, so series with very different levels sit on one
# scale:
#
#   bias % = 100 * (mean predicted - mean observed) / mean observed
#
# pooled over a rung's taxa as a ratio of sums (n-weighted bias over n-weighted observed
# mean), so a rare taxon with a near-zero mean cannot inflate it. For the biomass rungs both
# means are on the fourth-root scale the models are fitted on; family richness is modelled
# untransformed, so its percentage is a percentage of the family count itself.
#
# ALL FIVE MODELS ARE SHOWN, not the best one per cell as in the main figure. Bias has no
# "best" in the skill sense -- a model can be unbiased and useless -- so the figure reports
# the level error of each model class directly. Colour is the series (the three biomass rungs,
# and family richness in black, as in fig2) and the point shapes match the main figure's model
# shapes, so the two read together.
#
# Reads the test-block predictions of scripts 02-05. Nothing is refitted.
#
# TRAIN/TEST ONLY: 9 training years (2000, 2001, 2003-2007, 2011-2012), 7 test years (2013-2019).
#
# Output: figures/figS1.{png,pdf}

if (want("S1")) invisible(local({
  MIN_RESID_DF <- 15                     # the filter used by functions.R and fig2
  RUNG_LAB <- NULL; COLS <- NULL          # set below, once the predictions are read
  # Goldfinch palette, as fig2
  PAL <- c(family = "#E09A42", class = "#A26F30", total = "#68481F", richness = "#000000")
  RUNGS <- names(PAL)
  # labels carry the taxa that survive the filters and are therefore actually plotted, computed
  # from the predictions rather than hard-coded, because a different boundary keeps a different
  # set. Canonically 29 of 57 families and 6 of 8 classes.
  rung_labels <- function(p, min_resid_df) {
    k <- p %>% filter(model == model[1]) %>% mutate(ry = paste(DBOreg, year)) %>%
      group_by(rung, taxon) %>%
      summarise(ok = n() - (n_distinct(stn) + n_distinct(ry)) >= min_resid_df, .groups = "drop") %>%
      group_by(rung) %>% summarise(n = sum(ok), .groups = "drop")
    out <- setNames(sprintf("%s (%d)", c(family = "Family", class = "Class", total = "Total",
                                         richness = "Richness")[k$rung], k$n), k$rung)[RUNGS]
    out["richness"] <- "Family richness"   # one series, a count of families: no taxon count
    out
  }
  MSHAPE <- c(rf_static = 15, rf_dynamic = 16, rf_svc = 17,
              gam_static = 18, gam_dynamic = 8)
  MLAB   <- c(rf_static = "RF static", rf_dynamic = "RF dynamic", rf_svc = "RF decomposed",
              gam_static = "GAM static", gam_dynamic = "GAM dynamic")
  PT <- 3.6

  p <- read_preds() %>% mutate(ry = paste(DBOreg, year))
  stopifnot(setequal(unique(p$rung), RUNGS))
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
  stopifnot(!anyNA(pool$rung_f))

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
    # the series legend sits inside the panel, top left, where every bar points down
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

  ggsave("figures/figS1.png", g, width = 160, height = 90, units = "mm", dpi = 300)
  ggsave("figures/figS1.pdf", g, width = 160, height = 90, units = "mm")
  cat("saved -> figures/figS1.png\n\n")

  cat("bias and the share of total squared error it carries\n")
  print(as.data.frame(pool %>%
    transmute(rung, model, mean_obs = round(obs, 3), bias = round(bias, 3),
              `bias_%_of_mean` = round(pct, 1), `bias_%_of_SSE` = round(share, 1)) %>%
    arrange(match(rung, RUNGS), match(model, names(MLAB)))), row.names = FALSE)

  cat("\nper-taxon bias, by rung\n")
  print(as.data.frame(res %>% group_by(rung) %>%
    summarise(taxa = n_distinct(taxon), min = round(min(bias), 3),
              median = round(median(bias), 3), max = round(max(bias), 3),
              .groups = "drop") %>%
    arrange(match(rung, RUNGS))), row.names = FALSE)
}))

# ==============================================================================================
# fig3  Abundance distribution, observed against predicted
# ==============================================================================================
#
# The abundance-distribution cells of fig2 as scatters, for the two single-series responses:
#
#   Total biomass     gam_static, the best total-rung abundance model in fig2
#   Family richness   gam_dynamic, the best richness abundance model in fig2
#
# One point per station: its mean over the test years (2013-2019), observed against predicted.
# That IS the abundance distribution component -- the decomposition takes the station effect as
# fitted(lm(v ~ station)), the station mean, centred on the grand mean. Plotting uncentred means
# shifts both axes by the same constant. Total biomass is on the fourth-root scale the model is
# fitted on. The dashed line is 1:1.
#
# Panel titles carry the abundance-component skill (1 - SSE/SS on the station projection),
# asserted equal to the saved skill of scripts 04 and 05.
#
# Regions take fig1's colours: the gold ramp south to north.
#
# Reads the predictions and skill of scripts 04 and 05. Nothing is refitted.
#
# Output: figures/fig3.{png,pdf}

if (want(3)) invisible(local({
  COLR <- c("DBO 1" = "#E09A42", "DBO 2" = "#A26F30", "DBO 3" = "#68481F")   # as fig1
  PANELS <- list(
    list(rung = "total",    model = "gam_static",  title = "Total biomass",
         what = "mean total biomass"),
    list(rung = "richness", model = "gam_dynamic", title = "Family richness",
         what = "mean family richness"))

  preds <- read_preds() %>% filter(holdout == "Train/test")
  skill <- read_skill()

  # abundance-component skill, as functions.R: first term of the sequential projection
  ab_skill <- function(p) {
    ss <- function(v) anova(lm(v ~ factor(p$stn)))[["Sum Sq"]][1]
    1 - ss(p$y - p$p) / ss(p$y)
  }

  panel <- function(P) {
    p <- filter(preds, rung == P$rung, model == P$model)
    stopifnot(n_distinct(p$taxon) == 1)
    sk  <- ab_skill(p)
    ref <- skill %>% filter(rung == P$rung, model == P$model, component == "abundance") %>%
      pull(skill)
    stopifnot(abs(sk - ref) < 1e-8)
    s <- p %>% group_by(stn, DBOreg) %>%
      summarise(obs = mean(y), pred = mean(p), .groups = "drop") %>%
      mutate(region = factor(paste("DBO", DBOreg), names(COLR)))
    cat(sprintf("%-15s %-11s %2d stations | abundance skill %+.3f | r %.3f | RMSE %.3f\n",
                P$title, P$model, nrow(s), sk, cor(s$obs, s$pred),
                sqrt(mean((s$obs - s$pred)^2))))

    lim <- range(c(s$obs, s$pred)); lim <- lim + c(-1, 1) * 0.05 * diff(lim)
    s %>% mutate(panel = sprintf("%s (prediction skill %+.2f)", P$title, sk)) %>%
      ggplot(aes(pred, obs, colour = region)) +
      geom_abline(slope = 1, intercept = 0, linetype = "22", colour = "grey45", linewidth = 0.4) +
      geom_point(size = 2.6) +
      facet_wrap(~ panel) +
      scale_colour_manual(values = COLR, name = NULL, drop = FALSE) +
      coord_equal(xlim = lim, ylim = lim) +
      labs(x = paste("Predicted", P$what), y = paste("Observed", P$what)) +
      theme_bw(base_size = 10) +
      theme(panel.grid.minor = element_blank(),
            strip.background = element_rect(fill = "grey95", colour = "grey80"))
  }

  g <- wrap_plots(map(PANELS, panel), nrow = 1) +
    plot_layout(guides = "collect") +
    plot_annotation(title = "Abundance distribution predictions",
                    theme = theme(plot.title = element_text(size = 11))) &
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

  ggsave("figures/fig3.png", g, width = 180, height = 100, units = "mm", dpi = 300)
  ggsave("figures/fig3.pdf", g, width = 180, height = 100, units = "mm")
  cat("saved -> figures/fig3.png\n\n")
}))

# ==============================================================================================
# fig4  Trajectory predictions: family richness (Global), total biomass (DBO 1, DBO 2)
# ==============================================================================================
#
# Three trajectories, one row each:
#   Global   family richness   the global trajectory: the year effect after station means
#   DBO 1    total biomass     the regional trajectory: that band's departure from the year effect
#   DBO 2    total biomass     as DBO 1
# EACH ROW SHOWS THE MODEL THAT WINS THAT CELL IN fig2: the winners are computed here from the
# saved test-block predictions exactly as fig2 does, and each panel's label names its model.
# Currently gam_dynamic for Global (richness) and rf_static for DBO 1 and DBO 2 (total biomass).
#
# OBSERVED values are drawn for every year (2000-2012 and 2013-2019); PREDICTIONS for the test
# years only. The training-year observations come from the response CSVs (fourth-root total
# biomass, untransformed richness); the test-year observations and predictions from
# data/{alpha_richness,total_biomass}_preds.rds (05, 04).
#
# Left column: the component trajectory. Right column: the same panel as plain means (the network
# mean for Global, the band mean for DBO 1 and DBO 2), nothing removed, so they retain the level
# and the 2013 step that the trajectory view takes out.
#
# The decomposition is applied WITHIN EACH BLOCK, as the canonical analysis does, so the
# test-block numbers reproduce fig2. Each block is therefore centred on its own means, and the
# step at the boundary (the dashed rule) is not readable from the trajectory column.
#
# Panel titles carry prediction skill, 1 - SSE/SS_obs on the plotted series over the test years.
# 2002 and 2008-2010 were not sampled, so the lines break there.
#
# Output: figures/fig4.{png,pdf}

if (want(4)) invisible(local({
  MLAB <- c(rf_static = "RF static", rf_dynamic = "RF dynamic", rf_svc = "RF decomposed",
            gam_static = "GAM static", gam_dynamic = "GAM dynamic")
  # one row per panel: response, trajectory component, and where its predictions live
  ROWS <- tibble(
    key   = c("Global richness", "DBO 1 total", "DBO 2 total"),
    resp  = c("Family richness", "Total biomass", "Total biomass"),
    panel = c("Global", "DBO 1", "DBO 2"),
    test  = c("alpha_richness", "total_biomass", "total_biomass"))
  # observed values of each response, on the modelled scale, for every station-year
  OBS_SRC <- list(
    total_biomass  = function() read_csv("data/dbo_class.csv", show_col_types = FALSE) %>%
                       filter(class == "Total") %>% transmute(StationNme, DataYear, y = biomass^0.25),
    alpha_richness = function() read_csv("data/dbo_richness.csv", show_col_types = FALSE) %>%
                       transmute(StationNme, DataYear, y = richness))
  REG <- read_csv("data/dbo_env.csv", show_col_types = FALSE) %>% distinct(StationNme, DataYear, DBOreg)

  # ---- which model each row shows: the winner of that cell in fig2 -----------------------------
  # Same computation as fig2's parts_of(): sequential station -> year -> region:year projections
  # of the error and of the observations over the test block, skill = 1 - SSE / SS_obs.
  PAN <- c("Global", "DBO 1", "DBO 2", "DBO 3")
  part_skill <- function(x) {
    ry <- paste(x$DBOreg, x$year)
    ss <- function(v) {
      f1 <- fitted(lm(v ~ factor(x$stn)))
      f2 <- fitted(lm(v ~ factor(x$stn) + factor(x$year)))
      f3 <- fitted(lm(v ~ factor(x$stn) + factor(x$year) + factor(ry)))
      c(Global = sum((f2 - f1)^2), tapply((f3 - f2)^2, paste("DBO", x$DBOreg), sum)[PAN[-1]])
    }
    1 - ss(x$y - x$p) / ss(x$y)
  }
  ROWS$model <- pmap_chr(ROWS, function(test, panel, ...) {
    lp <- readRDS(sprintf("data/%s_preds.rds", test)) %>% filter(holdout == "Train/test")
    w <- lp %>% group_split(model) %>%
      map_dfr(~ tibble(model = .x$model[1], panel = PAN, skill = part_skill(.x))) %>%
      filter(panel == !!panel) %>% slice_max(skill, n = 1, with_ties = FALSE)
    w$model
  })

  # ---- each row's series: observed in both blocks, predicted in the test block -------------------
  comp <- function(v, stn, yr, ry) {
    f1 <- fitted(lm(v ~ factor(stn)))
    f2 <- fitted(lm(v ~ factor(stn) + factor(yr)))
    f3 <- fitted(lm(v ~ factor(stn) + factor(yr) + factor(ry)))
    list(global = as.numeric(f2 - f1), regional = as.numeric(f3 - f2))
  }
  one_row <- function(key, resp, panel, test, model) {
    te <- readRDS(sprintf("data/%s_preds.rds", test)) %>%
      filter(holdout == "Train/test", model == !!model) %>%
      transmute(stn, reg = paste("DBO", DBOreg), year, y, p, set = "test")
    tr <- OBS_SRC[[test]]() %>% filter(DataYear < min(te$year)) %>%
      left_join(REG, by = c("StationNme", "DataYear")) %>%
      transmute(stn = StationNme, reg = paste("DBO", DBOreg), year = DataYear, y,
                p = NA_real_, set = "train")
    stopifnot(nrow(tr) > 0, !anyNA(tr$y), !anyNA(tr$reg))
    cc <- bind_rows(tr, te) %>% mutate(ry = paste(reg, year)) %>% group_split(set) %>%
      map_dfr(function(b) {
        a <- comp(b$y, b$stn, b$year, b$ry)
        e <- if (b$set[1] == "test") comp(b$p, b$stn, b$year, b$ry)
             else list(global = NA_real_, regional = NA_real_)
        mutate(b, og = a$global, pg = e$global, orr = a$regional, prr = e$regional)
      })
    if (panel != "Global") cc <- filter(cc, reg == panel)
    trj <- cc %>% group_by(year, set) %>%
      summarise(Observed = mean(if (panel == "Global") og else orr),
                Predicted = mean(if (panel == "Global") pg else prr), .groups = "drop")
    raw <- cc %>% group_by(year, set) %>%
      summarise(Observed = mean(y), Predicted = mean(p), .groups = "drop")
    bind_rows(mutate(trj, view = "trajectory"), mutate(raw, view = "mean")) %>%
      mutate(key = key, resp = resp, panel = panel, model = model)
  }
  ser <- pmap_dfr(ROWS, one_row)
  cat("fig4 rows use fig2's winners:",
      paste(sprintf("%s %s", ROWS$key, ROWS$model), collapse = " | "), "\n")

  pred_skill <- function(s) {
    t <- filter(s, set == "test")
    1 - sum((t$Observed - t$Predicted)^2) / sum((t$Observed - mean(t$Observed))^2)
  }

  # ---- r, RMSE and prediction skill per panel, test years ----------------------------------------
  cat("\n")
  print(as.data.frame(ser %>% filter(set == "test") %>% group_by(key, view) %>%
    summarise(r = round(cor(Observed, Predicted), 3),
              RMSE = round(sqrt(mean((Observed - Predicted)^2)), 3),
              skill = round(1 - sum((Observed - Predicted)^2) / sum((Observed - mean(Observed))^2), 3),
              .groups = "drop") %>%
    mutate(key = factor(key, ROWS$key), view = factor(view, c("trajectory", "mean"))) %>%
    arrange(key, view)), row.names = FALSE)

  # ---- figure: one row per panel, trajectory left, mean series right ----------------------------
  # Goldfinch palette: observed the dark step of the gold ramp, predicted gold
  OBS5 <- "#68481F"; PRD5 <- "#E09A42"
  YRS <- range(ser$year)
  BOUND <- (max(ser$year[ser$set == "train"]) + min(ser$year[ser$set == "test"])) / 2

  panel4 <- function(k, v) {
    s <- filter(ser, key == k, view == v)
    ylab <- if (v == "trajectory") sprintf("Component trajectory\n(%s)", tolower(s$resp[1]))
            else sprintf("Mean %s", tolower(s$resp[1]))
    # the response is named on the y axis; the strip carries panel, model and skill
    ttl <- sprintf("%s, %s (prediction skill %+.2f)", s$panel[1], MLAB[[s$model[1]]], pred_skill(s))
    s %>% select(year, Observed, Predicted) %>% complete(year = YRS[1]:YRS[2]) %>%
      pivot_longer(c(Observed, Predicted), names_to = "series", values_to = "val") %>%
      mutate(strip = ttl) %>%
      ggplot(aes(year, val, colour = series)) +
      geom_vline(xintercept = BOUND, linetype = "22", colour = "grey45", linewidth = 0.7) +
      geom_line(linewidth = 0.8, na.rm = TRUE) + geom_point(size = 1.7, na.rm = TRUE) +
      facet_wrap(~ strip) +
      scale_colour_manual(values = c(Observed = OBS5, Predicted = PRD5), name = NULL) +
      scale_x_continuous(breaks = seq(2002, 2018, 4), limits = YRS) +
      scale_y_continuous(expand = expansion(mult = c(0.08, 0.08))) +
      labs(x = NULL, y = ylab) +
      theme_bw(base_size = 10) +
      theme(panel.grid.minor = element_blank(),
            strip.background = element_rect(fill = "grey95", colour = "grey80"),
            strip.text = element_text(size = 8.5))
  }

  g4 <- wrap_plots(unlist(lapply(ROWS$key, function(k)
          list(panel4(k, "trajectory"), panel4(k, "mean"))), recursive = FALSE), ncol = 2) +
    plot_layout(guides = "collect", axes = "collect_x") +
    plot_annotation(title = "Trajectory predictions",
                    theme = theme(plot.title = element_text(size = 11))) &
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
  ggsave("figures/fig4.png", g4, width = 180, height = 165, units = "mm", dpi = 300)
  ggsave("figures/fig4.pdf", g4, width = 180, height = 165, units = "mm")
  cat("saved -> figures/fig4.png\n\n")
}))

# ==============================================================================================
# fig5  Community turnover predictions (GDM), 3 x 3
# ==============================================================================================
#
# Community turnover (beta) from data/beta_richness_preds.rds (written by
# scripts/06_fit_beta_richness.R), observed against predicted Bray-Curtis dissimilarity:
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
# Output: figures/fig5.{png,pdf}

if (want(5)) invisible(local({
  glev <- c("Within DBO 1", "Within DBO 2", "Within DBO 3",
            "DBO 1 - DBO 2", "DBO 1 - DBO 3", "DBO 2 - DBO 3")
  tlev <- paste("DBO", 1:3)
  # Goldfinch palette: within-region pairs gold, between-region pairs the dark step of the gold
  # ramp. Temporal pairs are same-station, so always within a region, and take the gold.
  kcols <- c("Within region" = "#E09A42", "Between regions" = "#68481F")
  kalpha <- c("Within region" = 0.5, "Between regions" = 0.35)   # gold is lighter, needs more

  allp <- readRDS("data/beta_richness_preds.rds") %>% filter(holdout == "Train/test")
  rng <- range(c(allp$obs, allp$pred))          # shared by the spatial panels
  skill_of <- function(o, p) 1 - sum((o - p)^2) / sum((o - mean(o))^2)

  spat <- allp %>% filter(model == "Spatial turnover") %>%
    mutate(block = "spatial", grp = factor(regpair, glev))
  temp <- allp %>% filter(model == "Temporal turnover") %>%
    mutate(block = "temporal", grp = factor(sub("^Within ", "", regpair), tlev), kind = "Within region")
  stopifnot(!anyNA(spat$grp), !anyNA(temp$grp), all(spat$kind %in% names(kcols)))
  cw <- spat %>% group_by(grp) %>% mutate(o = obs - mean(obs), p = pred - mean(pred)) %>% ungroup()
  cat(sprintf("fig5 spatial pooled: r %+.3f, skill %+.3f | within-group centred r %+.3f\n",
              cor(spat$obs, spat$pred), skill_of(spat$obs, spat$pred), cor(cw$o, cw$p)))
  cat(sprintf("fig5 temporal pooled: r %+.3f, skill %+.3f\n",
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
  ggsave("figures/fig5.png", g6, width = 180, height = 215, units = "mm", dpi = 300)
  ggsave("figures/fig5.pdf", g6, width = 180, height = 215, units = "mm")
  cat("saved -> figures/fig5.png\n\n")

  print(as.data.frame(ann %>% transmute(block, panel = as.character(grp), n,
                                        r = round(r, 3), skill = round(skill, 3))), row.names = FALSE)
}))

# ==============================================================================================
# figS2  Total biomass: prediction skill of all five models (supplementary)
# ==============================================================================================
#
# fig2's cells for total biomass, with every model rather than only the best: the same
# decomposition of the test block (abundance distribution; global and regional trajectories;
# station trajectory) and the same skill, 1 - SSE / SS_obs. Drawn in fig2's style, with shape the
# model and colour total biomass's.
#
# THE AXIS IS CUT at CUT (-0.2). A model below it is drawn at the cut, its stem broken just above
# the cut (a gap with a break mark), and its true value printed beneath.
#
# The best model per cell is asserted equal to fig2's winners (data/randomization_test.rds).
#
# Output: figures/figS2.{png,pdf}

if (want("S2")) invisible(local({
  CUT <- -0.2
  COL <- "#68481F"                                  # total biomass, as in fig2
  GROUND <- "#F2F0EF"                               # fig2's ground under negative skill
  MSHAPE <- c(rf_static = 15, rf_dynamic = 16, rf_svc = 17, gam_static = 18, gam_dynamic = 8)
  MLAB   <- c(rf_static = "RF static", rf_dynamic = "RF dynamic", rf_svc = "RF decomposed",
              gam_static = "GAM static", gam_dynamic = "GAM dynamic")

  p <- readRDS("data/total_biomass_preds.rds") %>% filter(holdout == "Train/test") %>%
    mutate(ry = paste(DBOreg, year))
  regs <- sort(unique(p$DBOreg))
  parts_of <- function(t) {
    g <- function(v) {
      f1 <- fitted(lm(v ~ factor(t$stn)))
      f2 <- fitted(lm(v ~ factor(t$stn) + factor(t$year)))
      f3 <- fitted(lm(v ~ factor(t$stn) + factor(t$year) + factor(t$ry)))
      by_reg <- function(x) as.numeric(tapply(x, t$DBOreg, sum)[regs])
      c(sum((f1 - mean(v))^2), sum((f2 - f1)^2), by_reg((f3 - f2)^2), sum((v - f3)^2))
    }
    tibble(part = c("ab", "tr_global", paste0("tr_", regs), "st"), e = g(t$y - t$p), o = g(t$y))
  }
  acc <- p %>% group_split(model) %>%
    map_dfr(~ parts_of(.x) %>% mutate(model = .x$model[1], skill = 1 - e / o))

  rt <- readRDS("data/randomization_test.rds") %>% filter(rung == "total")
  chk <- acc %>% group_by(part) %>% slice_max(skill, n = 1, with_ties = FALSE) %>% ungroup() %>%
    inner_join(rt, by = "part")
  stopifnot(nrow(chk) == 6, all(chk$model.x == chk$model.y),
            max(abs(chk$skill - chk$observed)) < 1e-9)
  print(as.data.frame(acc %>% mutate(skill = round(skill, 3), model = MLAB[model]) %>%
    select(model, part, skill) %>% pivot_wider(names_from = part, values_from = skill)),
    row.names = FALSE)

  LAB <- c(ab = "All regions", tr_global = "Global", tr_1 = "DBO 1", tr_2 = "DBO 2",
           tr_3 = "DBO 3", st = "All regions")
  XLEV <- c("All regions", "Global", "DBO 1", "DBO 2", "DBO 3")
  TTL <- c(ab = "a  Abundance\n    distribution", tr = "b  Global and regional trajectory",
           st = "c  Station\n    trajectory")
  d <- acc %>%
    mutate(panel = factor(TTL[str_sub(part, 1, 2)], TTL), x = factor(LAB[part], XLEV),
           mshape = factor(MLAB[model], MLAB),
           off = skill < CUT, y = pmax(skill, CUT),
           lab = ifelse(off, sprintf("%.2f", skill), NA_character_))
  TOP <- ceiling(max(d$skill) * 20) / 20
  GAP <- c(CUT + 0.022, CUT + 0.048)                # where a cut stem is broken
  dodge <- position_dodge(width = 0.75)

  g <- ggplot(d, aes(x, y, group = mshape, shape = mshape)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0, fill = GROUND, colour = NA) +
    geom_hline(yintercept = 0, colour = "black", linewidth = 0.45) +
    geom_linerange(aes(ymin = 0, ymax = y), position = dodge, linewidth = 1.1, colour = COL,
                   show.legend = FALSE) +
    # the break: a gap in the stem in the ground colour, and a slanted double stroke across it.
    # Drawn from the full table (NA where a stem is not cut) so the dodge matches the stems.
    geom_linerange(aes(ymin = ifelse(off, GAP[1], NA), ymax = ifelse(off, GAP[2], NA)),
                   position = dodge, linewidth = 2.6, colour = GROUND, na.rm = TRUE,
                   show.legend = FALSE) +
    geom_text(aes(y = mean(GAP), label = ifelse(off, "=", NA)), angle = 30, size = 4.6,
              colour = COL, position = dodge, na.rm = TRUE, show.legend = FALSE) +
    geom_point(size = 3.2, position = dodge, colour = COL) +
    geom_text(aes(y = CUT - 0.015, label = lab), position = dodge, size = 2.4, colour = "grey15",
              angle = 90, hjust = 1, na.rm = TRUE, show.legend = FALSE) +
    facet_grid(. ~ panel, scales = "free_x", space = "free_x") +
    scale_shape_manual(values = setNames(as.integer(MSHAPE), MLAB), name = "Model") +
    scale_y_continuous(breaks = seq(CUT, 1, 0.1), labels = function(z) sprintf("%.1f", z)) +
    coord_cartesian(ylim = c(CUT - 0.1, TOP), expand = FALSE) +
    guides(shape = guide_legend(override.aes = list(colour = "black", size = 2.6), nrow = 1)) +
    labs(x = NULL, y = "Skill  (1 - SSE / SS)", title = "Total biomass, all models") +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          panel.border = element_rect(colour = "grey55", linewidth = 0.4),
          strip.background = element_blank(),
          strip.text = element_text(size = 9, face = "bold", hjust = 0, vjust = 1, lineheight = 0.95),
          axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 8, colour = "grey15"),
          legend.position = "bottom", legend.key.size = unit(3.8, "mm"),
          legend.margin = margin(0, 0, 0, 0), legend.text = element_text(size = 8),
          legend.title = element_text(size = 8.5), plot.title = element_text(size = 10))
  ggsave("figures/figS2.png", g, width = 175, height = 105, units = "mm", dpi = 300)
  ggsave("figures/figS2.pdf", g, width = 175, height = 105, units = "mm")
  cat("saved -> figures/figS2.png\n\n")
}))

# ==============================================================================================
# figS3, figS4  SHAP attribution of prediction skill, RF dynamic (supplementary)
# ==============================================================================================
#
# How each variable moves RF dynamic's test-set skill in each of fig2's six components:
#   figS3  total biomass       figS4  family richness
# Panels, row by row: abundance distribution, Global, DBO 1, DBO 2, DBO 3, station trajectory.
#
# SHAP values come from scripts 04 and 05 (data/<response>_shap_rf_dynamic.rds): TreeSHAP of the
# same forest as the saved rf_dynamic predictions, background = the training rows, so each test
# prediction splits exactly into a baseline plus one value per variable, p = base + sum_j phi_j.
# Latitude and longitude are summed into one variable.
#
# Every component is a linear projection g of the test block (fig2's station -> year ->
# region:year decomposition; for a DBO panel, restricted to that band's rows), so
# g(p) = sum_j g(phi_j) and the constant baseline drops out. The component's skill then splits
# exactly across variables:
#   skill = sum_j [ 2<g(y), g(phi_j)> - <g(phi_j), g(p)> ] / ||g(y)||^2
# A positive bar moves the predicted component toward the observed one, a negative bar away.
# The bars of a panel sum to its skill, asserted below.
#
# Output: figures/figS3.{png,pdf}, figures/figS4.{png,pdf}

if (want("S3", "S4")) invisible(local({
  PARTS <- c(ab = "Abundance distribution", tr_global = "Global", tr_1 = "DBO 1", tr_2 = "DBO 2",
             tr_3 = "DBO 3", st = "Station trajectory")
  NICE <- c(Depth = "Depth", Position = "Latitude/longitude", Temp = "Bottom temperature",
            Salinity = "Bottom salinity", integchla = "Integrated chl a", sedchla = "Sediment chl a",
            Ammonia = "Ammonia", NiTriTra = "Nitrite + nitrate", Silicate = "Silicate",
            phigte5 = "Silt and clay (>=5 phi)", TOC = "Sediment TOC", cn = "Sediment C:N")

  attribute <- function(name) {
    sh <- readRDS(sprintf("data/%s_shap_rf_dynamic.rds", name)) %>%
      mutate(var = ifelse(feature %in% c("Latitude", "Longitude"), "Position", feature))
    stopifnot(all(sh$var %in% names(NICE)))
    x <- sh %>% group_by(stn, DBOreg, year, y, p, base, var) %>%
      summarise(phi = sum(phi), .groups = "drop") %>%
      pivot_wider(names_from = var, values_from = phi)
    vars <- intersect(names(NICE), names(x))
    stopifnot(max(abs(x$base + rowSums(x[vars]) - x$p)) < 1e-8)
    # the SHAP forest is the saved rf_dynamic forest
    sv <- readRDS(sprintf("data/%s_preds.rds", name)) %>%
      filter(holdout == "Train/test", model == "rf_dynamic")
    m <- inner_join(select(x, stn, year, p), select(sv, stn, year, p), by = c("stn", "year"))
    stopifnot(nrow(m) == nrow(sv), nrow(m) == nrow(x), max(abs(m$p.x - m$p.y)) < 1e-8)

    reg <- as.character(x$DBOreg)
    S <- factor(x$stn); Y <- factor(x$year); R <- factor(paste(reg, x$year))
    q1 <- qr(model.matrix(~ S)); q2 <- qr(model.matrix(~ S + Y)); q3 <- qr(model.matrix(~ S + Y + R))
    G <- function(v, k) {
      f1 <- qr.fitted(q1, v); f2 <- qr.fitted(q2, v); f3 <- qr.fitted(q3, v)
      switch(k, ab = f1 - mean(v), tr_global = f2 - f1,
             tr_1 = (f3 - f2) * (reg == "1"), tr_2 = (f3 - f2) * (reg == "2"),
             tr_3 = (f3 - f2) * (reg == "3"), st = v - f3)
    }
    map_dfr(names(PARTS), function(k) {
      gy <- G(x$y, k); gp <- G(x$p, k); SS <- sum(gy^2)
      skill <- 1 - sum((gy - gp)^2) / SS
      ck <- map_dbl(vars, function(v) { gj <- G(x[[v]], k); (2 * sum(gy * gj) - sum(gj * gp)) / SS })
      stopifnot(abs(sum(ck) - skill) < 1e-8)
      tibble(part = k, skill = skill, var = vars, contrib = ck)
    })
  }

  draw <- function(name, resp, stem) {
    res <- attribute(name)
    cat(sprintf("%s (%s): skill by component, bars sum to these\n", stem, resp))
    print(round(setNames(distinct(res, part, skill)$skill, PARTS[distinct(res, part, skill)$part]), 3))
    lab <- res %>% distinct(part, skill) %>%
      mutate(t = sprintf("%s\nprediction skill %+.2f", PARTS[part], skill))
    pd <- res %>% left_join(select(lab, part, t), by = "part") %>%
      mutate(panel = factor(t, lab$t[match(names(PARTS), lab$part)]),
             var = factor(NICE[var], rev(NICE[names(NICE) %in% res$var])), sign = contrib > 0)
    g <- ggplot(pd, aes(contrib, var, fill = sign)) +
      geom_vline(xintercept = 0, linewidth = 0.45) +
      geom_col(width = 0.65) +
      # one shared variable axis, named on the left column only
      facet_wrap(~ panel, ncol = 2, scales = "free_x") +
      scale_fill_manual(values = c(`TRUE` = "#E09A42", `FALSE` = "#977F5C"), guide = "none") +
      labs(x = "Contribution to prediction skill", y = NULL,
           title = sprintf("SHAP attribution of prediction skill: %s, RF dynamic", resp)) +
      theme_bw(base_size = 9.5) +
      theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_line(linewidth = 0.25),
            strip.background = element_rect(fill = "grey95", colour = "grey80"),
            strip.text = element_text(size = 8.5), plot.title = element_text(size = 10.5))
    ggsave(sprintf("figures/%s.png", stem), g, width = 180, height = 200, units = "mm", dpi = 300)
    ggsave(sprintf("figures/%s.pdf", stem), g, width = 180, height = 200, units = "mm")
    cat(sprintf("saved -> figures/%s.png\n\n", stem))
  }

  if (want("S3")) draw("total_biomass", "total biomass", "figS3")
  if (want("S4")) draw("alpha_richness", "family richness", "figS4")
}))
