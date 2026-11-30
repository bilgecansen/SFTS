# Wrangle PEP725 phenology data for the space-time equivalence (STE) diagnostic
#
# Produces data/data_pep725.rds: one row per station x year x species with the
# response (leaf/flower day-of-year), station coordinates, and a temperature
# covariate (growing degree days) decomposed into spatial / temporal / residual
# components + a one-year lag -- mirroring wrangle_bbs_data.R.
#
# ---------------------------------------------------------------------------
# Three independent switches isolate what changes between the synthetic
# prototype and the real analysis. Everything downstream (GDD, lag,
# decomposition, RF, diagnostic) is identical regardless of these.
#
#   pep_source     "synthetic" = freely available pep725 synthetic data
#                  "import"    = real PEP725 CSVs (pep_import, free login)
#   climate_source "eobs"      = E-OBS daily Tmean extracted with terra
#                  "synthetic" = self-contained synthetic temperature field
#   response_type  "observed"  = observed day-of-year
#                  "simulated" = DOY simulated from the covariate (positive
#                                control: equal spatial/temporal sensitivity)
# ---------------------------------------------------------------------------

library(tidyverse)
library(data.table)
library(foreach)
library(pep725)

pep_source <- "synthetic"
climate_source <- "eobs"
response_type <- "observed"

# Analysis choices ---------------------------------------------------------

# Species set. In the synthetic crop subset leaf unfolding (phase 11) is sparse,
# so we prototype on the densely sampled woody spring phase = flowering (60).
# The real run targets forest trees (Betula pendula, Fagus sylvatica,
# Quercus robur) at leaf unfolding (phase 11).
target_species <- c(
  "Malus domestica",
  "Prunus domestica",
  "Prunus cerasus",
  "Prunus avium",
  "Prunus persica",
  "Pyrus communis",
  "Prunus armeniaca"
)
target_phase <- 60L # BBCH: 60 = beginning of flowering (prototype); 11 = leaf unfolding (real)

# GDD accumulation window: base 5 C, Jan 1 -> DOY 90 (fixed pre-event window).
gdd_base <- 5
gdd_doy_end <- 90

# Keep only biologically plausible spring events (QC out DOY = 0 / autumn errors
# and any event before the accumulation window closes).
doy_min <- 95
doy_max <- 180

# E-OBS starts in 1950; earlier station-years have no covariate and are dropped.
min_year <- 1950L

# Cap stations per species for a fast run. Set to Inf for the full analysis.
max_stn_per_species <- 300

eobs_path <- "data/tg_ens_mean_0.25deg_reg_v33.0e.nc"


# Load phenology ----------------------------------------------------------

pep <- switch(pep_source,
  synthetic = pep_download(quiet = TRUE),
  # Real PEP725 CSVs downloaded from https://pep725.eu (free login).
  import = pep_import(path = "data/Data_PEP725_all"),
  stop("unknown pep_source")
)
setDT(pep)

phen <- pep[
  species %in% target_species &
    phase_id == target_phase &
    !is.na(day) & day >= doy_min & day <= doy_max &
    year >= min_year &
    !is.na(lon) & !is.na(lat)
]
phen[, alt := ifelse(is.na(alt), 0, alt)] # a few stations lack altitude
phen <- phen[, .(s_id, species, lon, lat, alt, year, day_obs = day)]
phen[, s_id := as.character(s_id)]

if (is.finite(max_stn_per_species)) {
  set.seed(42)
  keep <- phen[, .(s_id = unique(s_id)), by = species][
    , .SD[sample(.N, min(.N, max_stn_per_species))], by = species
  ]
  phen <- phen[keep, on = c("species", "s_id")]
}


# Temperature covariate: daily Tmean -> GDD -------------------------------

# Unique station table and the years each station needs (observed years plus the
# prior year, so the one-year lag is available).
stations <- unique(phen[, .(s_id, lon, lat, alt)])
need_years <- unique(rbind(
  phen[, .(s_id, year)],
  phen[, .(s_id, year = year - 1L)]
))[year >= min_year]

#' Daily mean temperature for the GDD window (DOY 1:doy_end) at each station-year,
#' as a long table (s_id, year, doy, tmean). Extracts E-OBS at the station
#' coordinates -- the same "gridded climate -> extract at site coords" pattern as
#' get_prism_data() in wrangle_bbs_data.R.
get_climate_daily_eobs <- function(stations, need_years, doy_end, eobs_path) {
  r <- terra::rast(eobs_path)
  d <- terra::time(r)
  yr <- as.integer(format(d, "%Y"))
  doy <- as.integer(lubridate::yday(d))

  yrs <- sort(unique(need_years$year))
  keep <- which(yr %in% yrs & doy <= doy_end)
  r <- r[[keep]]
  keep_yr <- yr[keep]
  keep_doy <- doy[keep]

  pts <- terra::vect(as.data.frame(stations), geom = c("lon", "lat"), crs = "EPSG:4326")
  r <- terra::crop(r, terra::ext(pts) + 0.5) # trim I/O to the station footprint

  ex <- terra::extract(r, pts, ID = FALSE) # rows = stations (in order), cols = layers
  colnames(ex) <- paste(keep_yr, keep_doy, sep = "_")
  ex$s_id <- stations$s_id

  dt <- melt(as.data.table(ex), id.vars = "s_id", variable.name = "yd", value.name = "tmean")
  dt <- dt[!is.na(tmean)]
  dt[, c("year", "doy") := tstrsplit(as.character(yd), "_", type.convert = TRUE)]
  dt[, .(s_id, year, doy, tmean)]
}

#' Self-contained synthetic temperature field with genuine spatial (lat/alt),
#' temporal (shared annual anomaly), and residual (station x year) structure.
#' Used only when climate_source == "synthetic".
get_climate_daily_synth <- function(stations, need_years, doy_end) {
  set.seed(7)
  stations <- copy(stations)
  stations[, spatial_base := 12 - 0.35 * (lat - 45) - 4 * (alt / 1000)]

  yrs <- sort(unique(need_years$year))
  year_anom <- data.table(
    year = yrs,
    yanom = 0.025 * (yrs - 1985) + rnorm(length(yrs), 0, 0.6)
  )

  grid <- need_years[stations, on = "s_id"][year_anom, on = "year", nomatch = 0]
  grid[, resid_sy := rnorm(.N, 0, 0.8)]

  daily <- grid[rep(seq_len(.N), each = doy_end)]
  daily[, doy := rep(seq_len(doy_end), times = nrow(grid))]
  daily[, tmean := (-6 + 0.18 * doy) + spatial_base + yanom + resid_sy +
    rnorm(.N, 0, 1.5)]
  daily[, .(s_id, year, doy, tmean)]
}

#' Accumulate growing degree days over DOY 1:doy_end at base temperature. A
#' station-year with any missing day in the window yields NA and is dropped.
compute_gdd <- function(daily, base, doy_end) {
  daily <- daily[doy <= doy_end]
  daily[, .(gdd = sum(pmax(0, tmean - base)), nday = .N), by = .(s_id, year)][
    nday == doy_end, .(s_id, year, gdd)
  ]
}

daily <- switch(climate_source,
  eobs = get_climate_daily_eobs(stations, need_years, gdd_doy_end, eobs_path),
  synthetic = get_climate_daily_synth(stations, need_years, gdd_doy_end),
  stop("unknown climate_source")
)

gdd <- compute_gdd(daily, gdd_base, gdd_doy_end)

# One-year lag of GDD.
gdd_lag <- copy(gdd)[, year := year + 1L]
setnames(gdd_lag, "gdd", "gdd_lag")
clim <- gdd[gdd_lag, on = c("s_id", "year"), nomatch = 0]


# Decompose the covariate (spatial / temporal / residual) -----------------
# Climate is species-independent, so decompose once over the full station x year
# grid, exactly as wrangle_bbs_data.R does for the PRISM bioclim variables.

decomp_vars <- c("gdd", "gdd_lag")

clim_dec <- as_tibble(clim) %>%
  # center without scaling
  dplyr::mutate(across(all_of(decomp_vars), ~ scale(., scale = FALSE)[, 1])) %>%
  # spatial component: mean by station across years
  dplyr::group_by(s_id) %>%
  dplyr::mutate(across(
    all_of(decomp_vars),
    ~ mean(., na.rm = TRUE),
    .names = "{.col}_spatial"
  )) %>%
  dplyr::ungroup() %>%
  # temporal component: mean by year across stations
  dplyr::group_by(year) %>%
  dplyr::mutate(across(
    all_of(decomp_vars),
    ~ mean(., na.rm = TRUE),
    .names = "{.col}_temporal"
  )) %>%
  dplyr::ungroup() %>%
  # residual = centered value - spatial - temporal
  dplyr::mutate(across(
    all_of(decomp_vars),
    ~ . -
      get(paste0(cur_column(), "_spatial")) -
      get(paste0(cur_column(), "_temporal")),
    .names = "{.col}_residual"
  ))


# Assemble analysis table -------------------------------------------------

data_pep <- phen %>%
  as_tibble() %>%
  inner_join(clim_dec, by = c("s_id", "year"))

# Response ----------------------------------------------------------------
if (response_type == "simulated") {
  # Positive control: simulate DOY from the decomposed covariate with equal
  # spatial and temporal sensitivity => STE holds by construction.
  ste_slope <- 6 # days earlier per SD of the (centered) GDD component
  gsd <- sd(data_pep$gdd)
  set.seed(99)
  stn_re <- tibble(
    s_id = unique(data_pep$s_id),
    stn_re = rnorm(length(unique(data_pep$s_id)), 0, 5)
  )
  data_pep <- data_pep %>%
    left_join(stn_re, by = "s_id") %>%
    mutate(
      day = 120 -
        (ste_slope / gsd) * (gdd_spatial + gdd_temporal + gdd_residual) +
        stn_re + rnorm(n(), 0, 4)
    ) %>%
    select(-stn_re)
} else {
  data_pep <- mutate(data_pep, day = day_obs)
}

data_pep <- data_pep %>%
  rename(site = s_id) %>%
  select(
    species, site, year, day, day_obs,
    lon, lat, alt,
    gdd, gdd_lag,
    ends_with("_spatial"), ends_with("_temporal"), ends_with("_residual")
  )

saveRDS(data_pep, "data/data_pep725.rds")

cat(
  "Saved data/data_pep725.rds:",
  "\n  source:", pep_source, "| climate:", climate_source, "| response:", response_type,
  "\n ", nrow(data_pep), "rows,",
  length(unique(data_pep$species)), "species,",
  length(unique(data_pep$site)), "stations,",
  "years", paste(range(data_pep$year), collapse = "-"), "\n"
)
