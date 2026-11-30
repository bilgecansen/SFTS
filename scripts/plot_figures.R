# Paper figures 1-8, all in one script.
#
#   fig1  study area map                                  (formerly scripts/plot_dbo_map.R)
#   fig2  skill by decomposition part, best model         (formerly scripts/plot_dbo_main.R)
#   fig3  bias, percent of the observed mean              (formerly scripts/plot_dbo_bias.R)
#   fig4  abundance distribution, observed vs predicted   (total biomass, family richness)
#   fig5  dynamic RF predictions, total biomass           (formerly scripts/plot_dyn_trajectory.R)
#   fig6  dynamic GAM predictions, family richness
#   fig7  GDM spatial turnover by region pair             (formerly scripts/plot_gdm_dbo.R)
#   fig8  GDM temporal turnover                           (formerly scripts/plot_gdm_dbo.R)
#
# SHAP attribution and the post-hoc calibrated models were removed from the analysis on
# 2026-11-30. Their code is in archive/scripts (plot_dyn_shap.R, plot_dyn_trajectory.R,
# plot_richness_shap_calibrated.R) and their figures in archive/figures.
#
# Run from the project root. With no arguments every figure is drawn; numbers pick a subset:
#   Rscript scripts/plot_figures.R          # all eight
#   Rscript scripts/plot_figures.R 2 3      # fig2 and fig3 only
# fig7 and fig8 are drawn by one section, so asking for either draws both.
#
# Each figure runs in its own local() scope, so no name leaks from one section to the next.
# Inputs are the data/*.rds files written by the wrangle_*, extract_sic.R, build_ice_vars.R,
# fit_ladder.R and fit_gdm_dbo.R scripts.
#
# Goldfinch palette throughout: the gold ramp #E09A42 / #A26F30 / #68481F (CIE L* 69/51/33),
# off-white #F2F0EF, brown #977F5C, black ink. Family richness, a different response from the
# biomass rungs, is drawn in black where it shares a figure with them.

suppressMessages({ library(tidyverse); library(sf); library(rnaturalearth); library(patchwork)
                   library(ranger); library(mgcv) })

args <- commandArgs(trailingOnly = TRUE)
FIGS <- if (length(args)) suppressWarnings(as.integer(args)) else 1:8
if (anyNA(FIGS) || !all(FIGS %in% 1:8)) stop("figure numbers must be among 1-8")
want <- function(...) any(c(...) %in% FIGS)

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

  stn <- readRDS("data/data_dbo_zeros.rds") %>%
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
# of the BEST-PERFORMING model among the five fitted by scripts/fit_ladder.R: three random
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

  p <- readRDS("data/ladder_preds.rds") %>%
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
  old <- readRDS("data/ladder_skill.rds")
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
    g <- ggplot(d, aes(x, skill, colour = rung, group = rung, shape = mshape)) +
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
      scale_y_continuous(breaks = seq(-1, 1, 0.1),
                         labels = function(z) sprintf("%.1f", z)) +
      coord_cartesian(ylim = c(BOT, TOP)) +
      # the series legend sits inside panel b, in the empty space above DBO 2 and DBO 3; the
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
          transmute(rung = factor(rung, RUNGS), part, skill = round(skill, 3)) %>%
          arrange(rung) %>%
          pivot_wider(id_cols = rung, names_from = part, values_from = skill)), row.names = FALSE)
}))

# ==============================================================================================
# fig3  Bias, percent of the observed mean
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
# Reads data/ladder_preds.rds. Nothing is refitted.
#
# TRAIN/TEST ONLY: 8 training years (2001, 2003-2007, 2011-2012), 7 test years (2013-2019).
#
# Output: figures/fig3.{png,pdf}

if (want(3)) invisible(local({
  MIN_RESID_DF <- 15                     # the filter used by fit_ladder.R and fig2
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

  p <- readRDS("data/ladder_preds.rds") %>% mutate(ry = paste(DBOreg, year))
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

  ggsave("figures/fig3.png", g, width = 160, height = 90, units = "mm", dpi = 300)
  ggsave("figures/fig3.pdf", g, width = 160, height = 90, units = "mm")
  cat("saved -> figures/fig3.png\n\n")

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
# fig4  Abundance distribution, observed against predicted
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
# asserted equal to data/ladder_skill.rds.
#
# Regions take fig1's colours: the gold ramp south to north.
#
# Reads data/ladder_preds.rds and data/ladder_skill.rds. Nothing is refitted.
#
# Output: figures/fig4.{png,pdf}

if (want(4)) invisible(local({
  COLR <- c("DBO 1" = "#E09A42", "DBO 2" = "#A26F30", "DBO 3" = "#68481F")   # as fig1
  PANELS <- list(
    list(rung = "total",    model = "gam_static",  title = "Total biomass",
         what = "mean total biomass"),
    list(rung = "richness", model = "gam_dynamic", title = "Family richness",
         what = "mean family richness"))

  preds <- readRDS("data/ladder_preds.rds") %>% filter(holdout == "Train/test")
  skill <- readRDS("data/ladder_skill.rds")

  # abundance-component skill, as fit_ladder.R: first term of the sequential projection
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

  ggsave("figures/fig4.png", g, width = 180, height = 100, units = "mm", dpi = 300)
  ggsave("figures/fig4.pdf", g, width = 180, height = 100, units = "mm")
  cat("saved -> figures/fig4.png\n\n")
}))

# ==============================================================================================
# fig5  Dynamic RF predictions, total biomass
# ==============================================================================================
#
# Global and regional trajectory components of total biomass, observed and predicted by the
# DYNAMIC model, across the training and test blocks.
#
# The dynamic model is raw spatiotemporal values plus Depth, Latitude and Longitude -- no
# decomposition of the environment, no ice -- with the full covariate set of the main analysis
# (scripts/fit_ladder.R, figures/fig2.png): ten environmental terms, phosphate excluded as
# everywhere in the workflow.
#
#   Global panel    the global trajectory: the year effect after station means
#   DBO panels      the regional trajectory: that band's departure from the year effect
#
# THE TWO HALVES ARE NOT THE SAME QUANTITY, and the dashed rule marks the boundary.
#   2001-2012   out-of-bag predictions, so each tree predicts only rows it did not see
#   2013-2019   ordinary predictions for a block the model never saw
#
# The decomposition is applied WITHIN EACH BLOCK, as the canonical analysis does, so the
# test-block numbers reproduce the ladder. A consequence is that each half is centred on its
# own means, so the two halves are not on a common baseline and the step at the boundary is
# not readable from this figure.
#
# 2002 and 2008-2010 were not sampled, so the lines break there.
#
# fig5's right-hand column shows the SAME model and the same panels as plain means: the
# network and region mean series with nothing removed, so they retain the level and the
# 2013 step that the trajectory view takes out.
#
# WHAT SEPARATES THE TWO COLUMNS is not one operation but two, and which dominates depends on
# the panel. The components remove station means -- f1 IS the station fit -- and, being
# deviations, the grand mean as well.
#   Global panel    station deviations sum to zero across the whole network, so they cancel
#                   out of a network-wide average and the only visible change is a shift by
#                   the grand mean.
#   DBO panels      two things go: the band's own level, and the network-wide year effect.
#                   The result is a different series, not a shifted one -- a band that simply
#                   tracks the network plots flat here however much biomass it holds.
#
# Output: figures/fig5.{png,pdf} (trajectory and mean series side by side, one row per panel)

if (want(5)) invisible(local({
  set.seed(1)
  NTREE <- 2000
  base <- c("Temp","Salinity","integchla","sedchla","Ammonia",
            "NiTriTra","Silicate","phigte5","TOC","cn")
  TERMS <- c("Depth", base, "Latitude", "Longitude")   # the full set, as fit_ladder.R

  env <- readRDS("data/decomp_dbo_traintest.rds") %>% select(-DBOreg)
  tot <- readRDS("data/dbo_resp_total.rds")

  d <- inner_join(tot, env, by = c("StationNme", "DataYear")) %>%
    transmute(stn = StationNme, reg = as.integer(as.character(DBOreg)), year = DataYear, set,
              y = biomass^0.25, across(all_of(TERMS)))
  stopifnot(nrow(d) == nrow(tot), !anyNA(d))

  tr <- filter(d, set == "train"); te <- filter(d, set == "test")
  m <- ranger(as.formula(paste("y ~", paste(TERMS, collapse = " + "))), data = tr,
              num.trees = NTREE, seed = 1, num.threads = 0)
  p <- bind_rows(mutate(tr, p = m$predictions),                       # out-of-bag
                 mutate(te, p = as.numeric(predict(m, data = as.data.frame(te))$predictions))) %>%
    mutate(ry = paste(reg, year))
  BOUND <- (max(tr$year) + min(te$year)) / 2

  # global and regional components, computed within each block
  comp <- function(v, stn, yr, ry) {
    f1 <- fitted(lm(v ~ factor(stn)))
    f2 <- fitted(lm(v ~ factor(stn) + factor(yr)))
    f3 <- fitted(lm(v ~ factor(stn) + factor(yr) + factor(ry)))
    list(global = as.numeric(f2 - f1), regional = as.numeric(f3 - f2))
  }
  cc <- p %>% group_split(set) %>% map_dfr(function(b) {
    a <- comp(b$y, b$stn, b$year, b$ry); e <- comp(b$p, b$stn, b$year, b$ry)
    tibble(reg = b$reg, year = b$year, set = b$set,
           og = a$global, pg = e$global, orr = a$regional, prr = e$regional)
  })

  PAN <- c("Global", "DBO 1", "DBO 2", "DBO 3")
  ser <- bind_rows(
    cc %>% group_by(year, set) %>%
      summarise(Observed = mean(og), Predicted = mean(pg), .groups = "drop") %>%
      mutate(panel = "Global"),
    cc %>% group_by(panel = paste("DBO", reg), year, set) %>%
      summarise(Observed = mean(orr), Predicted = mean(prr), .groups = "drop")) %>%
    mutate(panel = factor(panel, PAN))

  # r and RMSE per panel and block, printed below. The standalone trajectory and mean-series
  # figures this used to draw (dyn_trajectory, dyn_series) are archived; fig5 shows both.
  fit_stats <- function(ser, PAN) {
    mutate(ser, panel = factor(panel, PAN)) %>% group_by(panel, set) %>%
      summarise(r = cor(Observed, Predicted), RMSE = sqrt(mean((Observed - Predicted)^2)),
                .groups = "drop")
  }

  S1 <- fit_stats(ser, PAN)

  # ---- the same panels as plain means: network and region mean series, nothing removed ----
  raw <- bind_rows(
    p %>% group_by(year, set) %>%
      summarise(Observed = mean(y), Predicted = mean(p), .groups = "drop") %>%
      mutate(panel = "Global"),
    p %>% group_by(panel = paste("DBO", reg), year, set) %>%
      summarise(Observed = mean(y), Predicted = mean(p), .groups = "drop"))
  S2 <- fit_stats(raw, PAN)

  cat("\n=== trajectory components ===\n")
  print(as.data.frame(S1 %>% transmute(panel, block = ifelse(set == "train", "fit", "forecast"),
                                       r = round(r, 3), RMSE = round(RMSE, 3))), row.names = FALSE)
  cat("\n=== full series, nothing removed ===\n")
  print(as.data.frame(S2 %>% transmute(panel, block = ifelse(set == "train", "fit", "forecast"),
                                       r = round(r, 3), RMSE = round(RMSE, 3),
                                       .groups = NULL)), row.names = FALSE)
  cat("\n=== the raw series ===\n")
  print(as.data.frame(raw %>% mutate(panel = factor(panel, c("Global","DBO 1","DBO 2","DBO 3"))) %>%
    arrange(panel, year) %>%
    transmute(panel, year, block = ifelse(set == "train", "fit", "forecast"),
              observed = round(Observed, 3), predicted = round(Predicted, 3),
              error = round(Predicted - Observed, 3))), row.names = FALSE)

  # ---- fig5: one row per panel (Global, DBO 1-3), trajectory left, mean series right ----
  # Each panel title carries its prediction skill: 1 - SSE/SS_obs on the plotted series over the
  # test block (2013-2019), SS about that block's mean observed value. Supersedes the four
  # presentation figures dyn_combined_{global,dbo1,dbo2,dbo3}.

  # Goldfinch palette: observed the dark step of the gold ramp, predicted gold
  OBS5 <- "#68481F"; PRD5 <- "#E09A42"

  pred_skill <- function(s) {
    t <- filter(s, set == "test")
    1 - sum((t$Observed - t$Predicted)^2) / sum((t$Observed - mean(t$Observed))^2)
  }

  panel5 <- function(s, pn, ylab) {
    s <- filter(s, panel == pn) %>% mutate(panel = as.character(panel))
    ttl <- sprintf("%s (prediction skill %+.2f)", pn, pred_skill(s))
    s %>% complete(panel, year = min(d$year):max(d$year)) %>%
      pivot_longer(c(Observed, Predicted), names_to = "series", values_to = "v") %>%
      mutate(panel = ttl) %>%
      ggplot(aes(year, v, colour = series)) +
      geom_vline(xintercept = BOUND, linetype = "22", colour = "grey45", linewidth = 0.4) +
      geom_line(linewidth = 0.8, na.rm = TRUE) + geom_point(size = 1.7, na.rm = TRUE) +
      facet_wrap(~ panel) +
      scale_colour_manual(values = c(Observed = OBS5, Predicted = PRD5), name = NULL) +
      scale_x_continuous(breaks = seq(2002, 2018, 4), limits = range(d$year)) +
      scale_y_continuous(expand = expansion(mult = c(0.08, 0.08))) +
      labs(x = NULL, y = ylab) +
      theme_bw(base_size = 10) +
      theme(panel.grid.minor = element_blank(),
            strip.background = element_rect(fill = "grey95", colour = "grey80"))
  }

  g5 <- wrap_plots(unlist(lapply(PAN, function(pn)
          list(panel5(ser, pn, "Component trajectory (total biomass)"), panel5(raw, pn, "Mean total biomass"))),
          recursive = FALSE), ncol = 2) +
    plot_layout(guides = "collect", axes = "collect_x", axis_titles = "collect") +
    plot_annotation(title = "Dynamic RF predictions",
                    theme = theme(plot.title = element_text(size = 11))) &
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
  ggsave("figures/fig5.png", g5, width = 180, height = 210, units = "mm", dpi = 300)
  ggsave("figures/fig5.pdf", g5, width = 180, height = 210, units = "mm")
  cat("saved -> figures/fig5.png\n")

  cat("\n=== fig5 prediction skill (test block, plotted series) ===\n")
  print(as.data.frame(tibble(panel = PAN,
    trajectory = round(map_dbl(PAN, ~ pred_skill(filter(ser, panel == .x))), 3),
    mean_series = round(map_dbl(PAN, ~ pred_skill(filter(raw, panel == .x))), 3))),
    row.names = FALSE)
}))

# ==============================================================================================
# fig6  Dynamic GAM predictions, family richness
# ==============================================================================================
#
# The network-wide (global) trajectory of family richness, observed and predicted by the
# dynamic GAM (gam_dynamic in scripts/fit_ladder.R, the best richness model on that component)
# with its full covariate set:
#
#   a  global trajectory, observed vs predicted
#   b  network mean richness, observed vs predicted
#
# Panels follow fig5:
#   2001-2012   LEAVE-ONE-OUT predictions over the 115 training station-years (a GAM has no
#               out-of-bag predictions; each row is predicted by a GAM fitted to the other 114)
#   2013-2019   ordinary predictions for the held-out block, asserted equal to gam_dynamic's
#               in data/ladder_preds.rds
#   the global component is computed WITHIN each block, so each half is centred on its own
#   means; the dashed rule marks the boundary
#   titles carry prediction skill, 1 - SSE/SS_obs on the plotted series over 2013-2019
#
# Model settings exactly as gam_fit() in fit_ladder.R: k = 5 smooths plus s(Latitude, Longitude,
# k = 12), select = TRUE, test covariates clamped to the training range, predictions truncated
# at zero. Phosphate is dropped. Richness is untransformed.
#
# Output: figures/fig6.{png,pdf}

if (want(6)) invisible(local({
  K <- 5; KS <- 12
  DROP <- "Phosphate"; BU <- "breakup"

  # ---- data, built as fit_ladder.R builds it --------------------------------------------------
  ice <- readRDS("data/data_sic_vars.rds") %>% select(StationNme, DataYear, all_of(BU)) %>%
    group_by(StationNme) %>%
    mutate(breakup = ifelse(is.na(breakup), median(breakup, na.rm = TRUE), breakup)) %>%
    ungroup()
  env <- readRDS("data/decomp_dbo_traintest.rds") %>%
    select(-starts_with(paste0(DROP, "_")), -all_of(DROP)) %>%
    inner_join(ice, by = c("StationNme", "DataYear"))
  env <- bind_rows(filter(env, set == "train"), filter(env, set == "test"))
  v <- setdiff(sub("_spatial$", "", grep("_spatial$", names(env), value = TRUE)), BU)
  TERMS <- c("Depth", v)

  d <- readRDS("data/dbo_resp_richness.rds") %>%
    inner_join(select(env, -DBOreg), by = c("StationNme", "DataYear")) %>%
    mutate(resp = richness)
  tr <- filter(d, set == "train"); te <- filter(d, set == "test")

  # fit on `dat`, clamp the new rows' covariates to its range, truncate predictions at zero
  gam_pred <- function(dat, nd) {
    rhs <- c(sprintf("s(%s, k=%d)", TERMS, K), sprintf("s(Latitude, Longitude, k=%d)", KS))
    m <- bam(as.formula(paste("resp ~", paste(rhs, collapse = " + "))), data = dat,
             method = "fREML", discrete = TRUE, select = TRUE)
    for (k in TERMS) nd[[k]] <- pmin(pmax(nd[[k]], min(dat[[k]])), max(dat[[k]]))
    pmax(as.numeric(predict(m, newdata = nd)), 0)
  }

  p_te <- gam_pred(tr, te)
  ref <- readRDS("data/ladder_preds.rds") %>% filter(rung == "richness", model == "gam_dynamic")
  cmp <- inner_join(tibble(stn = te$StationNme, year = te$DataYear, p = p_te), ref,
                    by = c("stn", "year"), suffix = c("", "_ref"))
  stopifnot(nrow(cmp) == nrow(ref), max(abs(cmp$p - cmp$p_ref)) < 1e-8)
  p_loo <- map_dbl(seq_len(nrow(tr)), function(i) gam_pred(tr[-i, ], tr[i, , drop = FALSE]))

  pc <- bind_rows(
    tibble(stn = tr$StationNme, year = tr$DataYear, set = "train", y = tr$resp, p = p_loo),
    tibble(stn = te$StationNme, year = te$DataYear, set = "test",  y = te$resp, p = p_te))
  BOUND <- (max(tr$DataYear) + min(te$DataYear)) / 2

  glob <- function(x, stn, yr) as.numeric(fitted(lm(x ~ factor(stn) + factor(yr))) -
                                           fitted(lm(x ~ factor(stn))))
  ser <- pc %>% group_split(set) %>% map_dfr(function(b)
    tibble(year = b$year, set = b$set, og = glob(b$y, b$stn, b$year),
           pg = glob(b$p, b$stn, b$year))) %>%
    group_by(year, set) %>% summarise(Observed = mean(og), Predicted = mean(pg), .groups = "drop")
  raw <- pc %>% group_by(year, set) %>%
    summarise(Observed = mean(y), Predicted = mean(p), .groups = "drop")
  pred_skill <- function(s) {
    t <- filter(s, set == "test")
    1 - sum((t$Observed - t$Predicted)^2) / sum((t$Observed - mean(t$Observed))^2)
  }

  # ---- figure ---------------------------------------------------------------------------------
  OBS <- "#68481F"; PRD <- "#E09A42"          # as fig5
  YR <- range(d$DataYear)

  theme_r <- theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95", colour = "grey80"),
          plot.tag = element_text(face = "bold", size = 11))

  series_panel <- function(s, ylab) {
    s %>% complete(year = YR[1]:YR[2]) %>%
      pivot_longer(c(Observed, Predicted), names_to = "series", values_to = "val") %>%
      mutate(panel = sprintf("Global (prediction skill %+.2f)", pred_skill(s))) %>%
      ggplot(aes(year, val, colour = series)) +
      geom_vline(xintercept = BOUND, linetype = "22", colour = "grey45", linewidth = 0.4) +
      geom_line(linewidth = 0.8, na.rm = TRUE) + geom_point(size = 1.7, na.rm = TRUE) +
      facet_wrap(~ panel) +
      scale_colour_manual(values = c(Observed = OBS, Predicted = PRD), name = NULL) +
      scale_x_continuous(breaks = seq(2002, 2018, 4), limits = YR) +
      scale_y_continuous(expand = expansion(mult = c(0.08, 0.08))) +
      labs(x = NULL, y = ylab) +
      theme_r
  }

  fig <- series_panel(ser, "Component trajectory (family richness)") + series_panel(raw, "Mean family richness") +
    plot_layout(guides = "collect") +
    plot_annotation(title = "Dynamic GAM predictions", tag_levels = "a",
                    theme = theme(plot.title = element_text(size = 11))) &
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

  ggsave("figures/fig6.png", fig, width = 180, height = 90, units = "mm", dpi = 300)
  ggsave("figures/fig6.pdf", fig, width = 180, height = 90, units = "mm")
  cat("saved -> figures/fig6.png\n\n")

  stats <- function(s, lab) s %>% group_by(set) %>%
    summarise(r = cor(Observed, Predicted), RMSE = sqrt(mean((Observed - Predicted)^2)),
              .groups = "drop") %>%
    transmute(series = lab, block = ifelse(set == "train", "fit (LOO)", "forecast"),
              r = round(r, 3), RMSE = round(RMSE, 3))
  cat("gam_dynamic, family richness\n")
  print(as.data.frame(bind_rows(stats(ser, "trajectory"), stats(raw, "mean series"))),
        row.names = FALSE)
  cat(sprintf("prediction skill, test block: trajectory %+.3f | mean series %+.3f\n\n",
              pred_skill(ser), pred_skill(raw)))
}))

# ==============================================================================================
# fig7 and fig8  GDM spatial and temporal turnover
# ==============================================================================================
#
# All GDM figures for the DBO community-turnover analysis.
# Reads data/gdm_dbo_preds.rds (written by scripts/fit_gdm_dbo.R) and produces the two
# canonical figures:
#
#   1. figures/fig7.{png,pdf}  spatial turnover by region pair
#   2. figures/fig8.{png,pdf}  temporal turnover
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

if (want(7, 8)) invisible(local({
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

  # ---- fig7: spatial turnover by region pair ---------------------------------------------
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

  out <- region_fig("Train/test", "fig7", "GDM spatial turnover by region pair, train/test")

  # ---- fig8: temporal turnover, one panel per region -------------------------------------
  tlev <- paste("DBO", 1:3)
  temp <- allp %>% filter(model == "Temporal turnover") %>%
    mutate(region = factor(sub("^Within ", "", regpair), tlev))
  stopifnot(!anyNA(temp$region))
  ann_t <- temp %>% group_by(region) %>%
    summarise(n = n(), r = cor(obs, pred), skill = skill_of(obs, pred), .groups = "drop")
  cat(sprintf("fig8 pooled: r %+.3f, skill %+.3f\n",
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
  ggsave("figures/fig8.png", p3, width = 185, height = 78, units = "mm", dpi = 300)
  ggsave("figures/fig8.pdf", p3, width = 185, height = 78, units = "mm", dpi = 300)
  cat("saved -> figures/fig8.png\n\n")

  print(as.data.frame(out), row.names = FALSE)
  cat("\n")
  print(as.data.frame(ann_t %>% transmute(figure = "fig8", region, n,
        r = round(r, 3), skill = round(skill, 3))), row.names = FALSE)
}))

