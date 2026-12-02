# Paper figures 1-4 and supplementary figures S1-S4, all in one script.
#
#   fig1   study area map                                  (formerly scripts/plot_dbo_map.R)
#   fig2   skill by decomposition part, best model         (formerly scripts/plot_dbo_main.R)
#   fig3   abundance distribution, observed vs predicted   (total biomass, family richness)
#   fig4   trajectory predictions, best model per panel    (family richness Global; total
#                                                           biomass DBO 1 and DBO 2)
#   figS1  bias, percent of the observed mean (supplementary; formerly scripts/plot_dbo_bias.R)
#   figS2  total biomass, skill of all five models per fig2 cell (supplementary)
#   figS3  SHAP attribution of RF dynamic's skill, total biomass (supplementary)
#   figS4  SHAP attribution of RF dynamic's skill, family richness (supplementary)
#
# 2026-12-01: figures renumbered. The bias figure became supplementary figS1. The former fig5
# (total biomass trajectories) and fig6 (family richness) were merged into fig4, and the former
# fig7 and fig8 (GDM spatial and temporal) into fig5. Later the same day community turnover was
# archived: fig5 is now archive/scripts/plot_beta_richness.R, fitted by
# archive/scripts/06_fit_beta_richness.R.
#
# SHAP attribution and the post-hoc calibrated models were removed from the analysis on
# 2026-11-30. Their code is in archive/scripts (plot_dyn_shap.R, plot_dyn_trajectory.R,
# plot_richness_shap_calibrated.R) and their figures in archive/figures.
#
# Run from the project root. With no arguments every figure is drawn; arguments pick a subset:
#   Rscript scripts/08_plot_figures.R          # all eight
#   Rscript scripts/08_plot_figures.R 2 S1     # fig2 and figS1 only
#
# Each figure runs in its own local() scope, so no name leaks from one section to the next.
# NOTHING IS FITTED OR SCORED HERE: every number a figure shows is read from a saved table. The
# only calculations are what a plot needs (station means for fig3, axis limits). Inputs are
# data/dbo_env.csv (fig1) and the tables written by scripts 02-05 and 07: each response's
# predictions, skill (with the best model per part), bias, trajectories and SHAP attribution, and
# the randomization test. The calculations are in scripts/functions.R.
#
# Goldfinch palette throughout: the gold ramp #E09A42 / #A26F30 / #68481F (CIE L* 69/51/33),
# off-white #F2F0EF, brown #977F5C, black ink. Family richness, a different response from the
# biomass rungs, is drawn in black where it shares a figure with them.

suppressMessages({
  library(tidyverse)
  library(sf)
  library(rnaturalearth)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
ALL <- c("1", "2", "3", "4", "S1", "S2", "S3", "S4")
FIGS <- if (length(args)) {
  toupper(sub("^fig", "", args, ignore.case = TRUE))
} else {
  ALL
}
if (!all(FIGS %in% ALL)) {
  stop("figures must be among 1-4 and S1-S4")
}
want <- function(...) any(as.character(c(...)) %in% FIGS)

# The saved tables of the four single-response scripts (02-05), stacked in this order
RESPONSES <- c(
  family = "family_biomass",
  class = "class_biomass",
  total = "total_biomass",
  richness = "alpha_richness"
)
read_table <- function(what, names = RESPONSES) {
  map_dfr(names, ~ readRDS(sprintf("data/%s_%s.rds", .x, what)))
}

# Goldfinch palette: one gold ramp, gold darkened toward black in sRGB to CIE lightness
# 69 / 51 / 33, and black for family richness. One shape and one label per model.
PAL <- c(
  family = "#E09A42",
  class = "#A26F30",
  total = "#68481F",
  richness = "#000000"
)
MSHAPE <- c(
  rf_static = 15,
  rf_dynamic = 16,
  rf_svc = 17,
  gam_static = 18,
  gam_dynamic = 8
)
MLAB <- c(
  rf_static = "RF static",
  rf_dynamic = "RF dynamic",
  rf_svc = "RF decomposed",
  gam_static = "GAM static",
  gam_dynamic = "GAM dynamic"
)

# series labels, with the number of taxa scored (n_taxa in the skill tables)
rung_labels <- function(skill) {
  k <- distinct(skill, rung, n_taxa)
  nm <- c(family = "Family", class = "Class", total = "Total", richness = "Richness")
  out <- setNames(sprintf("%s (%d)", nm[k$rung], k$n_taxa), k$rung)[names(PAL)]
  out["richness"] <- "Family richness" # one series, a count of families: no taxon count
  out
}

# the best model of every fig2 cell, with its randomization-test p; stops if 07 tested other
# winners than the skill tables now mark
read_best <- function() {
  rt <- readRDS("data/randomization_test.rds")
  best <- read_table("skill") %>%
    filter(best) %>%
    left_join(select(rt, rung, part, rt_model = model, p), by = c("rung", "part"))
  stopifnot(nrow(best) == 24, !anyNA(best$p), all(best$model == best$rt_model))
  best
}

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

if (want(1)) {
  invisible(local({
    suppressMessages(sf_use_s2(FALSE))

    # Goldfinch palette, as fig2: the regions take the gold ramp south to north (CIE L* 69/51/33);
    # sea is the palette's off-white, land its brown at 40% flattened onto white, ink is black.
    COLR <- c("DBO 1" = "#E09A42", "DBO 2" = "#A26F30", "DBO 3" = "#68481F")
    SEA <- "#F2F0EF"
    LAND <- "#D5CCBE"
    BROWN <- "#977F5C"
    CRS_AA <- 3338

    stn <- read_csv("data/dbo_env.csv", show_col_types = FALSE) %>%
      group_by(StationNme, DBOreg) %>%
      summarise(
        Latitude = mean(Latitude),
        Longitude = mean(Longitude),
        .groups = "drop"
      ) %>%
      mutate(region = paste("DBO", DBOreg))
    stopifnot(nrow(stn) == 16)

    ll <- function(lon, lat) {
      st_as_sf(
        tibble(lon = lon, lat = lat),
        coords = c("lon", "lat"),
        crs = 4326
      ) %>%
        st_transform(CRS_AA)
    }
    xy <- function(x) as.data.frame(st_coordinates(x))

    pts <- st_as_sf(stn, coords = c("Longitude", "Latitude"), crs = 4326) %>%
      st_transform(CRS_AA)
    # The Chukotka peninsula straddles the dateline -- its eastern tip is near 170 W but the body of
    # it lies at POSITIVE longitudes -- so any longitude crop amputates it and the closed polygon
    # reads as an island. Crop on LATITUDE only, which is dateline-safe.
    #
    # Even then the crop box has edges at +/-180 and the polygon OUTLINE is drawn along them,
    # leaving a diagonal seam across the Chukotka landmass in Albers. So the polygon supplies the
    # FILL ONLY (colour = NA) and the outline comes from the coastline linework, which has no such
    # edge: cutting a line at the dateline simply ends it, it does not draw anything.
    # st_crop's notes on planar lon/lat geometry and constant attributes are expected here
    land <- suppressMessages(suppressWarnings(st_crop(
      ne_countries(scale = "medium", returnclass = "sf"),
      st_bbox(c(xmin = -180, xmax = 180, ymin = 0, ymax = 89.5), crs = 4326)
    ))) %>%
      st_transform(CRS_AA)
    coast <- ne_coastline(scale = "medium", returnclass = "sf") %>%
      st_transform(CRS_AA)

    bb <- as.numeric(st_bbox(pts))
    lim <- c(bb[1] - 70e3, bb[3] + 150e3, bb[2] - 95e3, bb[4] + 95e3)

    hull <- pts %>%
      group_by(region) %>%
      summarise(do_union = TRUE) %>%
      st_convex_hull() %>%
      st_buffer(20e3)

    lab <- bind_cols(
      tibble(
        txt = c("ALASKA", "CHUKOTKA", "St Lawrence I."),
        face = c("bold", "bold", "italic")
      ),
      xy(ll(c(-165.3, -174.0, -170.3), c(64.9, 65.6, 63.4)))
    )

    # The three regions are named on the map instead of in a legend, in their own colour. Each
    # label sits the SAME distance from its hull's edge: the hull is buffered by LAB_GAP and the
    # point on that buffer furthest along the chosen direction is taken, which is exactly LAB_GAP
    # from the boundary regardless of how big or oddly shaped the hull is.
    LAB_GAP <- 42e3
    DIRS <- list(
      `DBO 1` = c(1, -0.5),
      `DBO 2` = c(0.9, -1),
      `DBO 3` = c(1, -0.55)
    )
    lab_pos <- function(h, u) {
      u <- u / sqrt(sum(u^2))
      cn <- st_coordinates(st_centroid(st_geometry(h)))[1, 1:2]
      co <- st_coordinates(st_boundary(st_buffer(st_geometry(h), LAB_GAP)))[,
        1:2
      ]
      co[which.max((co[, 1] - cn[1]) * u[1] + (co[, 2] - cn[2]) * u[2]), ]
    }
    reg <- map_dfr(names(COLR), function(r) {
      v <- lab_pos(filter(hull, region == r), DIRS[[r]])
      tibble(region = r, X = v[1], Y = v[2])
    })

    # Scale bar, anchored by panel fraction. Coordinates are Albers metres, so a bar of a given
    # length in metres is true at the projection's standard parallels and near enough elsewhere
    # over an 835 km frame.
    SB_KM <- 200
    sb_x <- lim[1] + 0.48 * diff(lim[1:2])
    sb_y <- lim[3] + 0.035 * diff(lim[3:4])
    sb_t <- diff(lim[3:4]) * 0.012 # tick half-height

    g <- ggplot() +
      geom_sf(data = land, fill = LAND, colour = NA) +
      geom_sf(data = coast, colour = BROWN, linewidth = 0.25) +
      # a light fill plus a thin outline in the region's colour: the darker ramp steps at a fill
      # alone come out the same tan as the land and read as islands
      geom_sf(
        data = hull,
        aes(fill = region, colour = region),
        alpha = 0.10,
        linewidth = 0.4,
        show.legend = FALSE
      ) +
      geom_sf(data = pts, aes(colour = region), size = 3) +
      geom_text(
        data = lab,
        aes(X, Y, label = txt, fontface = face),
        size = 2.9,
        colour = "#6E5D45"
      ) +
      geom_text(
        data = reg,
        aes(X, Y, label = region, colour = region),
        size = 3.6,
        fontface = 2,
        show.legend = FALSE
      ) +
      ggrepel::geom_text_repel(
        data = bind_cols(stn, xy(pts)),
        aes(X, Y, label = StationNme),
        size = 2.5,
        colour = "black",
        # sea-coloured halo, so hull outlines break around the text
        bg.colour = SEA,
        bg.r = 0.18,
        max.overlaps = Inf,
        seed = 1,
        point.padding = 0.35,
        box.padding = 0.4,
        min.segment.length = 0.15,
        segment.colour = BROWN,
        segment.size = 0.3
      ) +
      annotate(
        "segment",
        x = sb_x,
        xend = sb_x + SB_KM * 1e3,
        y = sb_y,
        yend = sb_y,
        colour = "black",
        linewidth = 0.7
      ) +
      annotate(
        "segment",
        x = c(sb_x, sb_x + SB_KM * 1e3),
        xend = c(sb_x, sb_x + SB_KM * 1e3),
        y = sb_y - sb_t,
        yend = sb_y + sb_t,
        colour = "black",
        linewidth = 0.7
      ) +
      annotate(
        "text",
        x = sb_x + SB_KM * 1e3 / 2,
        y = sb_y,
        label = paste(SB_KM, "km"),
        vjust = -0.7,
        size = 3,
        colour = "black"
      ) +
      coord_sf(xlim = lim[1:2], ylim = lim[3:4], expand = FALSE) +
      # 180 is omitted deliberately: in Albers that meridian cuts diagonally across the upper
      # left of the panel and reads as a seam through the Chukotka landmass
      scale_x_continuous(breaks = seq(-176, -164, 4)) +
      scale_y_continuous(breaks = seq(60, 70, 2)) +
      scale_colour_manual(values = COLR, name = NULL) +
      scale_fill_manual(values = COLR, guide = "none") +
      labs(x = NULL, y = NULL) +
      theme_bw(base_size = 10) +
      theme(
        panel.grid = element_line(colour = "#E2DDD7", linewidth = 0.25),
        panel.background = element_rect(fill = SEA),
        axis.text = element_text(size = 8, colour = "grey30"),
        legend.position = "none",
        plot.margin = margin(2, 3, 2, 2)
      )

    # ---- locator inset: the same projection, five times the extent, with the main panel boxed ---
    ctr <- c(mean(lim[1:2]), mean(lim[3:4]))
    Z <- 9
    ilim <- c(
      ctr[1] + c(-1, 1) * Z * diff(lim[1:2]) / 2,
      ctr[2] + c(-1, 1) * Z * diff(lim[3:4]) / 2
    )
    box <- st_as_sfc(st_bbox(
      c(xmin = lim[1], xmax = lim[2], ymin = lim[3], ymax = lim[4]),
      crs = CRS_AA
    ))

    ins <- ggplot() +
      geom_sf(data = land, fill = LAND, colour = NA) +
      geom_sf(data = coast, colour = BROWN, linewidth = 0.15) +
      geom_sf(data = box, fill = NA, colour = "grey15", linewidth = 0.5) +
      coord_sf(xlim = ilim[1:2], ylim = ilim[3:4], expand = FALSE) +
      theme_void() +
      theme(
        panel.background = element_rect(fill = SEA, colour = NA),
        panel.border = element_rect(
          fill = NA,
          colour = "black",
          linewidth = 0.7
        ),
        plot.margin = margin(0, 0, 0, 0)
      )

    g <- g +
      inset_element(
        ins,
        left = 0.004,
        bottom = 0.70,
        right = 0.304,
        top = 0.996,
        align_to = "panel"
      )

    ggsave(
      "figures/fig1.png",
      g,
      width = 138,
      height = 145,
      units = "mm",
      dpi = 300
    )
    ggsave("figures/fig1.pdf", g, width = 138, height = 145, units = "mm")
  }))
}

# ==============================================================================================
# fig2  Skill by decomposition part, best model per cell
# ==============================================================================================
#
# Main figure for the manuscript.
#
# For each cell -- one component, one region or aggregate, one series -- this reports the skill
# of the BEST-PERFORMING model among the five fitted by scripts 02-05: three random
# forests (static, dynamic, decomposed + Lat/Long) and two hierarchical GAMs (static, dynamic).
# Which model wins varies by cell.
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
# Reads the skill tables of scripts 02-05, where the best model of each part is marked, and the
# randomization test of 07.
#
# Every part is a piece of the same four-way decomposition (station -> year -> region:year ->
# residual; four_parts() in functions.R).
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
# SIGNIFICANCE. Each cell's value was tested by scripts/07_randomization_test.R against its
# winning model refitted on training data with the response shuffled (1000 shuffles). Cells with
# p < 0.05 are drawn at full strength, the rest faded. The fading has no legend; the caption
# explains it. The winners 07 tested must be the winners the skill tables mark (read_best()).
#
# Output: figures/fig2.{png,pdf}

if (want(2)) {
  invisible(local({
    PT <- 3.6
    FLOOR <- -0.15
    RUNG_LAB <- rung_labels(read_table("skill"))
    COLS <- setNames(as.character(PAL[names(RUNG_LAB)]), RUNG_LAB)
    SIGLAB <- c("p < 0.05", "not significant")
    best <- read_best() %>%
      mutate(sig = factor(ifelse(p < 0.05, SIGLAB[1], SIGLAB[2]), SIGLAB))

    # ---- assemble ---------------------------------------------------------------------------
    LAB <- c(
      ab = "All regions",
      tr_global = "Global",
      tr_1 = "DBO 1",
      tr_2 = "DBO 2",
      tr_3 = "DBO 3",
      st = "All regions"
    )
    # One shared level order across panels, with the two aggregate categories ahead of the
    # bands. free_x drops the unused levels in each panel, so the single-category panels show
    # just "All regions" and "Global" sits leftmost in the trajectory panel.
    XLEV <- c("All regions", "Global", "DBO 1", "DBO 2", "DBO 3")
    PANEL <- list(
      # panel letters lead the title; the indent lines the second row up under the first word
      ab = list(lev = "ab", title = "a  Abundance\n    distribution"),
      tr = list(
        lev = c("tr_global", "tr_1", "tr_2", "tr_3"),
        title = "b  Global and regional trajectory"
      ),
      st = list(lev = "st", title = "c  Station\n    trajectory")
    )

    dodge <- position_dodge(width = 0.68, preserve = "single")

    # facet_grid with a single row: scales = "free_x" gives each panel its own categories and
    # space = "free_x" makes panel width proportional to how many it has
    make_fig <- function(keys, stem, width) {
      lev <- unlist(map(PANEL[keys], "lev"))
      ttl <- map_chr(PANEL[keys], "title")
      d <- best %>%
        filter(part %in% lev) %>%
        mutate(
          panel = factor(ttl[str_sub(part, 1, 2)], ttl),
          x = factor(LAB[part], XLEV),
          rung = factor(RUNG_LAB[rung], RUNG_LAB),
          mshape = factor(MLAB[model], MLAB)
        )
      stopifnot(!any(is.na(d$panel)), !any(is.na(d$x)), !any(is.na(d$rung)))

      # the axis follows the data to the next 0.05 at both ends, never above -0.15 at the bottom
      TOP <- ceiling(max(d$skill) * 20) / 20
      BOT <- min(FLOOR, floor(min(d$skill) * 20) / 20)
      g <- ggplot(
        d,
        aes(x, skill, colour = rung, group = rung, shape = mshape, alpha = sig)
      ) +
        # negative skill (worse than the observed mean) sits on a light grey ground
        annotate(
          "rect",
          xmin = -Inf,
          xmax = Inf,
          ymin = -Inf,
          ymax = 0,
          fill = "#F2F0EF",
          colour = NA
        ) +
        geom_hline(yintercept = 0, colour = "black", linewidth = 0.45) +
        geom_linerange(
          aes(ymin = 0, ymax = skill),
          position = dodge,
          linewidth = 1.1,
          show.legend = FALSE
        ) +
        geom_point(size = PT, position = dodge) +
        facet_grid(. ~ panel, scales = "free_x", space = "free_x") +
        scale_colour_manual(values = COLS, name = NULL) +
        scale_shape_manual(
          values = setNames(as.integer(MSHAPE), MLAB),
          name = "Best model"
        ) +
        scale_alpha_manual(
          values = setNames(c(1, 0.28), SIGLAB),
          name = "Randomization test",
          drop = FALSE
        ) +
        scale_y_continuous(breaks = seq(-1, 1, 0.1), labels = function(z) {
          sprintf("%.1f", z)
        }) +
        coord_cartesian(ylim = c(BOT, TOP)) +
        # the series legend sits inside panel b, in the empty space above DBO 2 and DBO 3; the
        # model legend runs as one row beneath the panels
        guides(
          colour = guide_legend(
            override.aes = list(size = 3.4, shape = 16),
            order = 1,
            position = "inside",
            ncol = 1
          ),
          shape = guide_legend(
            override.aes = list(colour = "black", size = 2.6, alpha = 1),
            order = 2,
            nrow = 1
          ),
          alpha = "none"
        ) +
        labs(x = NULL, y = "Skill  (1 - SSE / SS)") +
        theme_bw(base_size = 10) +
        theme(
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.border = element_rect(colour = "grey55", linewidth = 0.4),
          strip.background = element_blank(),
          strip.text = element_text(
            size = 9,
            face = "bold",
            hjust = 0,
            vjust = 1,
            lineheight = 0.95
          ),
          axis.text.y = element_text(size = 8),
          axis.text.x = element_text(size = 8, colour = "grey15"),
          legend.position = "bottom",
          legend.box = "vertical",
          legend.spacing.y = unit(0.6, "mm"),
          legend.position.inside = c(0.80, 0.97),
          legend.justification.inside = c(1, 1),
          legend.background = element_rect(
            fill = alpha("white", 0.9),
            colour = NA
          ),
          legend.key.size = unit(3.8, "mm"),
          legend.margin = margin(0, 0, 0, 0),
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 8.5)
        )

      ggsave(
        sprintf("figures/%s.png", stem),
        g,
        width = width,
        height = 105,
        units = "mm",
        dpi = 300
      )
      ggsave(
        sprintf("figures/%s.pdf", stem),
        g,
        width = width,
        height = 105,
        units = "mm"
      )
    }

    make_fig(c("ab", "tr", "st"), "fig2", 175)
  }))
}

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
# That identity is checked taxon by taxon in bias_of() (functions.R). Between this figure and
# the main one the whole of the squared error is therefore accounted for.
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
# Reads the bias tables of scripts 02-05 (bias_of() in functions.R).
#
# TRAIN/TEST ONLY: 9 training years (2000, 2001, 2003-2007, 2011-2012), 7 test years (2013-2019).
#
# Output: figures/figS1.{png,pdf}

if (want("S1")) {
  invisible(local({
    PT <- 3.6
    RUNG_LAB <- rung_labels(read_table("skill"))
    COLS <- setNames(as.character(PAL[names(RUNG_LAB)]), RUNG_LAB)

    pool <- read_table("bias") %>%
      mutate(
        rung_f = factor(RUNG_LAB[rung], RUNG_LAB),
        x = factor(MLAB[model], MLAB)
      )
    stopifnot(!anyNA(pool$rung_f))

    # the axis follows the data out to the next 5%, always including zero
    LO <- min(0, floor(min(pool$pct) / 5) * 5)
    HI <- max(0, ceiling(max(pool$pct) / 5) * 5)

    dodge <- position_dodge(width = 0.68, preserve = "single")
    g <- ggplot(pool, aes(x, pct, colour = rung_f, group = rung_f, shape = x)) +
      geom_hline(yintercept = 0, colour = "black", linewidth = 0.45) +
      geom_linerange(
        aes(ymin = 0, ymax = pct),
        position = dodge,
        linewidth = 1.1,
        show.legend = FALSE
      ) +
      geom_point(
        size = PT,
        position = dodge,
        show.legend = c(colour = TRUE, shape = FALSE)
      ) +
      scale_colour_manual(values = COLS, name = NULL) +
      scale_shape_manual(
        values = setNames(as.integer(MSHAPE), MLAB),
        guide = "none"
      ) +
      scale_y_continuous(breaks = seq(-100, 100, 5), labels = function(z) {
        ifelse(z == 0, "0%", sprintf("%+.0f%%", z))
      }) +
      coord_cartesian(ylim = c(LO, HI)) +
      # the series legend sits inside the panel, top left, where every bar points down
      guides(
        colour = guide_legend(
          override.aes = list(size = 3.4, shape = 16),
          position = "inside",
          ncol = 1
        )
      ) +
      labs(x = NULL, y = "Bias") +
      theme_bw(base_size = 10) +
      theme(
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.border = element_rect(colour = "grey55", linewidth = 0.4),
        axis.text.x = element_text(size = 8.5, colour = "grey15"),
        axis.text.y = element_text(size = 8),
        legend.position.inside = c(0.015, 0.97),
        legend.justification.inside = c(0, 1),
        legend.background = element_rect(
          fill = alpha("white", 0.9),
          colour = NA
        ),
        legend.key.size = unit(3.8, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.text = element_text(size = 8)
      )

    ggsave(
      "figures/figS1.png",
      g,
      width = 160,
      height = 90,
      units = "mm",
      dpi = 300
    )
    ggsave("figures/figS1.pdf", g, width = 160, height = 90, units = "mm")
  }))
}

# ==============================================================================================
# fig3  Abundance distribution, observed against predicted
# ==============================================================================================
#
# The abundance-distribution cells of fig2 as scatters, for the two single-series responses:
#
#   Total biomass, Family richness
#
# Each panel shows the model that wins that response's abundance-distribution cell in fig2
# (best in the skill tables of 04 and 05).
#
# One point per station: its mean over the test years (2013-2019), observed against predicted.
# That IS the abundance distribution component -- the decomposition takes the station effect as
# fitted(lm(v ~ station)), the station mean, centred on the grand mean. Plotting uncentred means
# shifts both axes by the same constant. Total biomass is on the fourth-root scale the model is
# fitted on. The dashed line is 1:1.
#
# Panel titles carry that cell's skill, read from the skill tables.
#
# Regions take fig1's colours: the gold ramp south to north.
#
# Reads the predictions and skill tables of scripts 04 and 05.
#
# Output: figures/fig3.{png,pdf}

if (want(3)) {
  invisible(local({
    COLR <- c("DBO 1" = "#E09A42", "DBO 2" = "#A26F30", "DBO 3" = "#68481F") # as fig1
    PANELS <- list(
      list(
        rung = "total",
        title = "Total biomass",
        what = "mean total biomass"
      ),
      list(
        rung = "richness",
        title = "Family richness",
        what = "mean family richness"
      )
    )

    preds <- read_table("preds") %>% filter(holdout == "Train/test")
    # each panel shows the model that wins the abundance-distribution cell in fig2
    best <- read_table("skill") %>% filter(best, part == "ab")

    panel <- function(P) {
      w <- filter(best, rung == P$rung)
      p <- filter(preds, rung == P$rung, model == w$model)
      stopifnot(nrow(w) == 1, n_distinct(p$taxon) == 1)
      sk <- w$skill
      # one point per station: its mean over the test years
      s <- p %>%
        group_by(stn, DBOreg) %>%
        summarise(obs = mean(y), pred = mean(p), .groups = "drop") %>%
        mutate(region = factor(paste("DBO", DBOreg), names(COLR)))

      lim <- range(c(s$obs, s$pred))
      lim <- lim + c(-1, 1) * 0.05 * diff(lim)
      s %>%
        mutate(panel = sprintf("%s (prediction skill %+.2f)", P$title, sk)) %>%
        ggplot(aes(pred, obs, colour = region)) +
        geom_abline(
          slope = 1,
          intercept = 0,
          linetype = "22",
          colour = "grey45",
          linewidth = 0.4
        ) +
        geom_point(size = 2.6) +
        facet_wrap(~panel) +
        scale_colour_manual(values = COLR, name = NULL, drop = FALSE) +
        coord_equal(xlim = lim, ylim = lim) +
        labs(x = paste("Predicted", P$what), y = paste("Observed", P$what)) +
        theme_bw(base_size = 10) +
        theme(
          panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95", colour = "grey80")
        )
    }

    g <- wrap_plots(map(PANELS, panel), nrow = 1) +
      plot_layout(guides = "collect") +
      plot_annotation(
        title = "Abundance distribution predictions",
        theme = theme(plot.title = element_text(size = 11))
      ) &
      theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

    ggsave(
      "figures/fig3.png",
      g,
      width = 180,
      height = 100,
      units = "mm",
      dpi = 300
    )
    ggsave("figures/fig3.pdf", g, width = 180, height = 100, units = "mm")
  }))
}

# ==============================================================================================
# fig4  Trajectory predictions: family richness (Global), total biomass (DBO 1, DBO 2)
# ==============================================================================================
#
# Three trajectories, one row each:
#   Global   family richness   the global trajectory: the year effect after station means
#   DBO 1    total biomass     the regional trajectory: that band's departure from the year effect
#   DBO 2    total biomass     as DBO 1
# EACH ROW SHOWS THE MODEL THAT WINS THAT CELL IN fig2 (best in the skill tables), and each
# panel's label names its model.
# Currently gam_dynamic for Global (richness) and rf_static for DBO 1 and DBO 2 (total biomass).
#
# OBSERVED values are drawn for every year (2000-2012 and 2013-2019); PREDICTIONS for the test
# years only. The series and their skill are read from
# data/{alpha_richness,total_biomass}_trajectories.rds (05, 04; trajectory_series() in
# functions.R).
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

if (want(4)) {
  invisible(local({
    # one row per panel: response, trajectory panel, the fig2 cell it shows, its saved tables
    ROWS <- tibble(
      key = c("Global richness", "DBO 1 total", "DBO 2 total"),
      resp = c("Family richness", "Total biomass", "Total biomass"),
      rung = c("richness", "total", "total"),
      panel = c("Global", "DBO 1", "DBO 2"),
      part = c("tr_global", "tr_1", "tr_2"),
      name = c("alpha_richness", "total_biomass", "total_biomass")
    )
    # each row shows the model that wins its cell in fig2
    ROWS <- ROWS %>%
      left_join(
        read_table("skill") %>% filter(best) %>% select(rung, part, model),
        by = c("rung", "part")
      )
    stopifnot(!anyNA(ROWS$model))
    ser <- pmap_dfr(ROWS, function(key, resp, panel, name, model, ...) {
      readRDS(sprintf("data/%s_trajectories.rds", name)) %>%
        filter(panel == !!panel, model == !!model) %>%
        mutate(key = key, resp = resp)
    })

    # ---- figure: one row per panel, trajectory left, mean series right ----------------------------
    # Goldfinch palette: observed the dark step of the gold ramp, predicted gold
    OBS5 <- "#68481F"
    PRD5 <- "#E09A42"
    YRS <- range(ser$year)
    BOUND <- (max(ser$year[ser$set == "train"]) +
      min(ser$year[ser$set == "test"])) /
      2

    panel4 <- function(k, v) {
      s <- filter(ser, key == k, view == v)
      ylab <- if (v == "trajectory") {
        sprintf("Component trajectory\n(%s)", tolower(s$resp[1]))
      } else {
        sprintf("Mean %s", tolower(s$resp[1]))
      }
      # the response is named on the y axis; the strip carries panel, model and skill
      ttl <- sprintf(
        "%s, %s (prediction skill %+.2f)",
        s$panel[1],
        MLAB[[s$model[1]]],
        s$skill[1]
      )
      s %>%
        select(year, Observed, Predicted) %>%
        complete(year = YRS[1]:YRS[2]) %>%
        pivot_longer(
          c(Observed, Predicted),
          names_to = "series",
          values_to = "val"
        ) %>%
        mutate(strip = ttl) %>%
        ggplot(aes(year, val, colour = series)) +
        geom_vline(
          xintercept = BOUND,
          linetype = "22",
          colour = "grey45",
          linewidth = 0.7
        ) +
        geom_line(linewidth = 0.8, na.rm = TRUE) +
        geom_point(size = 1.7, na.rm = TRUE) +
        facet_wrap(~strip) +
        scale_colour_manual(
          values = c(Observed = OBS5, Predicted = PRD5),
          name = NULL
        ) +
        scale_x_continuous(breaks = seq(2002, 2018, 4), limits = YRS) +
        scale_y_continuous(expand = expansion(mult = c(0.08, 0.08))) +
        labs(x = NULL, y = ylab) +
        theme_bw(base_size = 10) +
        theme(
          panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95", colour = "grey80"),
          strip.text = element_text(size = 8.5)
        )
    }

    g4 <- wrap_plots(
      unlist(
        lapply(ROWS$key, function(k) {
          list(panel4(k, "trajectory"), panel4(k, "mean"))
        }),
        recursive = FALSE
      ),
      ncol = 2
    ) +
      plot_layout(guides = "collect", axes = "collect_x") +
      plot_annotation(
        title = "Trajectory predictions",
        theme = theme(plot.title = element_text(size = 11))
      ) &
      theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
    ggsave(
      "figures/fig4.png",
      g4,
      width = 180,
      height = 165,
      units = "mm",
      dpi = 300
    )
    ggsave("figures/fig4.pdf", g4, width = 180, height = 165, units = "mm")
  }))
}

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
# Reads the total-biomass skill table of 04.
#
# Output: figures/figS2.{png,pdf}

if (want("S2")) {
  invisible(local({
    CUT <- -0.2
    COL <- "#68481F" # total biomass, as in fig2
    GROUND <- "#F2F0EF" # fig2's ground under negative skill
    acc <- read_table("skill", RESPONSES["total"])
    invisible(read_best()) # stops if 07 tested other winners

    LAB <- c(
      ab = "All regions",
      tr_global = "Global",
      tr_1 = "DBO 1",
      tr_2 = "DBO 2",
      tr_3 = "DBO 3",
      st = "All regions"
    )
    XLEV <- c("All regions", "Global", "DBO 1", "DBO 2", "DBO 3")
    TTL <- c(
      ab = "a  Abundance\n    distribution",
      tr = "b  Global and regional trajectory",
      st = "c  Station\n    trajectory"
    )
    d <- acc %>%
      mutate(
        panel = factor(TTL[str_sub(part, 1, 2)], TTL),
        x = factor(LAB[part], XLEV),
        mshape = factor(MLAB[model], MLAB),
        off = skill < CUT,
        y = pmax(skill, CUT),
        lab = ifelse(off, sprintf("%.2f", skill), NA_character_)
      )
    TOP <- ceiling(max(d$skill) * 20) / 20
    GAP <- c(CUT + 0.022, CUT + 0.048) # where a cut stem is broken
    dodge <- position_dodge(width = 0.75)

    g <- ggplot(d, aes(x, y, group = mshape, shape = mshape)) +
      annotate(
        "rect",
        xmin = -Inf,
        xmax = Inf,
        ymin = -Inf,
        ymax = 0,
        fill = GROUND,
        colour = NA
      ) +
      geom_hline(yintercept = 0, colour = "black", linewidth = 0.45) +
      geom_linerange(
        aes(ymin = 0, ymax = y),
        position = dodge,
        linewidth = 1.1,
        colour = COL,
        show.legend = FALSE
      ) +
      # the break: a gap in the stem in the ground colour, and a slanted double stroke across it.
      # Drawn from the full table (NA where a stem is not cut) so the dodge matches the stems.
      geom_linerange(
        aes(ymin = ifelse(off, GAP[1], NA), ymax = ifelse(off, GAP[2], NA)),
        position = dodge,
        linewidth = 2.6,
        colour = GROUND,
        na.rm = TRUE,
        show.legend = FALSE
      ) +
      geom_text(
        aes(y = mean(GAP), label = ifelse(off, "=", NA)),
        angle = 30,
        size = 4.6,
        colour = COL,
        position = dodge,
        na.rm = TRUE,
        show.legend = FALSE
      ) +
      geom_point(size = 3.2, position = dodge, colour = COL) +
      geom_text(
        aes(y = CUT - 0.015, label = lab),
        position = dodge,
        size = 2.4,
        colour = "grey15",
        angle = 90,
        hjust = 1,
        na.rm = TRUE,
        show.legend = FALSE
      ) +
      facet_grid(. ~ panel, scales = "free_x", space = "free_x") +
      scale_shape_manual(
        values = setNames(as.integer(MSHAPE), MLAB),
        name = "Model"
      ) +
      scale_y_continuous(breaks = seq(CUT, 1, 0.1), labels = function(z) {
        sprintf("%.1f", z)
      }) +
      coord_cartesian(ylim = c(CUT - 0.1, TOP), expand = FALSE) +
      guides(
        shape = guide_legend(
          override.aes = list(colour = "black", size = 2.6),
          nrow = 1
        )
      ) +
      labs(
        x = NULL,
        y = "Skill  (1 - SSE / SS)",
        title = "Total biomass, all models"
      ) +
      theme_bw(base_size = 10) +
      theme(
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.border = element_rect(colour = "grey55", linewidth = 0.4),
        strip.background = element_blank(),
        strip.text = element_text(
          size = 9,
          face = "bold",
          hjust = 0,
          vjust = 1,
          lineheight = 0.95
        ),
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8, colour = "grey15"),
        legend.position = "bottom",
        legend.key.size = unit(3.8, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 8.5),
        plot.title = element_text(size = 10)
      )
    ggsave(
      "figures/figS2.png",
      g,
      width = 175,
      height = 105,
      units = "mm",
      dpi = 300
    )
    ggsave("figures/figS2.pdf", g, width = 175, height = 105, units = "mm")
  }))
}

# ==============================================================================================
# figS3, figS4  SHAP attribution of prediction skill and bias, RF dynamic (supplementary)
# ==============================================================================================
#
# How each variable moves RF dynamic's test-set skill in fig2's abundance distribution and
# trajectories, and its bias:
#   figS3  total biomass       figS4  family richness
# Panels, row by row: abundance distribution, Global, DBO 1, DBO 2, DBO 3, bias.
#
# Reads data/<response>_shap_attribution.rds from scripts 04 and 05: TreeSHAP of the saved
# rf_dynamic forest, with each part's skill and the bias split exactly across the variables
# (shap_attribution() in functions.R, which states the formulas). Latitude and longitude are
# summed into one variable. In a skill panel a positive bar moves the predicted component toward
# the observed one, a negative bar away, and the bars sum to the panel's skill.
#
# The bias panel is in percent of the observed mean, as figS1. Its first bar is the baseline gap,
# the bias the forest would have with every variable at its training average, and the others
# each variable's push on the mean prediction; all its bars add up to the bias.
#
# Output: figures/figS3.{png,pdf}, figures/figS4.{png,pdf}

if (want("S3", "S4")) {
  invisible(local({
    PARTS <- c(
      ab = "Abundance distribution",
      tr_global = "Global",
      tr_1 = "DBO 1",
      tr_2 = "DBO 2",
      tr_3 = "DBO 3",
      bias = "Bias"
    )
    NICE <- c(
      Depth = "Depth",
      Position = "Latitude/longitude",
      Temp = "Bottom temperature",
      Salinity = "Bottom salinity",
      integchla = "Integrated chl a",
      sedchla = "Sediment chl a",
      Ammonia = "Ammonia",
      NiTriTra = "Nitrite + nitrate",
      Silicate = "Silicate",
      phigte5 = "Silt and clay (>=5 phi)",
      TOC = "Sediment TOC",
      cn = "Sediment C:N"
    )

    draw <- function(name, resp, stem) {
      res <- readRDS(sprintf("data/%s_shap_attribution.rds", name)) %>%
        filter(part %in% names(PARTS))
      stopifnot(all(res$var %in% c("Baseline", names(NICE))))

      # one panel per part. The bias panel has one more bar, the baseline gap, drawn dark; its
      # bars add up to the bias as the skill panels' bars add up to their skill.
      one <- function(k, xlab = NULL, show_y = TRUE) {
        d <- filter(res, part == k)
        lev <- rev(NICE[names(NICE) %in% d$var])
        if (k == "bias") lev <- c(lev, Baseline = "Baseline")
        d <- d %>%
          mutate(
            lab = ifelse(var == "Baseline", "Baseline", NICE[var]),
            lab = factor(lab, lev),
            kind = ifelse(var == "Baseline", "base", ifelse(contrib > 0, "pos", "neg")),
            strip = ifelse(
              k == "bias",
              sprintf("Bias\n%+.1f%% of the observed mean", total),
              sprintf("%s\nprediction skill %+.2f", PARTS[[k]], total)
            )
          )
        ggplot(d, aes(contrib, lab, fill = kind)) +
          geom_vline(xintercept = 0, linewidth = 0.45) +
          geom_col(width = 0.65) +
          facet_wrap(~strip) +
          scale_fill_manual(
            values = c(pos = "#E09A42", neg = "#977F5C", base = "#68481F"),
            guide = "none"
          ) +
          labs(x = xlab, y = NULL) +
          theme_bw(base_size = 9.5) +
          theme(
            panel.grid.minor = element_blank(),
            panel.grid.major.y = element_line(linewidth = 0.25),
            strip.background = element_rect(fill = "grey95", colour = "grey80"),
            strip.text = element_text(size = 8.5),
            axis.text.y = if (show_y) element_text() else element_blank(),
            axis.ticks.y = if (show_y) element_line() else element_blank()
          )
      }

      # the variable names on the left column only, and on the bias panel, which has its own.
      # free() keeps the bias panel's names inside its cell, so they do not push the right
      # column over.
      g <- wrap_plots(
        one("ab"),
        one("tr_global", show_y = FALSE),
        one("tr_1"),
        one("tr_2", show_y = FALSE),
        one("tr_3", xlab = "Contribution to prediction skill"),
        free(one("bias", xlab = "Contribution to bias\n(% of the observed mean)")),
        ncol = 2,
        heights = c(1, 1, 13 / 12)
      ) +
        plot_annotation(
          title = sprintf(
            "SHAP attribution of prediction skill and bias: %s, RF dynamic",
            resp
          ),
          theme = theme(plot.title = element_text(size = 10.5))
        )
      ggsave(
        sprintf("figures/%s.png", stem),
        g,
        width = 180,
        height = 205,
        units = "mm",
        dpi = 300
      )
      ggsave(
        sprintf("figures/%s.pdf", stem),
        g,
        width = 180,
        height = 205,
        units = "mm"
      )
    }

    if (want("S3")) {
      draw("total_biomass", "total biomass", "figS3")
    }
    if (want("S4")) draw("alpha_richness", "family richness", "figS4")
  }))
}
