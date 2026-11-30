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

suppressMessages({ library(tidyverse); library(sf); library(rnaturalearth)
                   library(patchwork) })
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
