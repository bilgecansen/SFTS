# Wrangle USA-NPN (Nature's Notebook) leaf-out data for the space-time
# equivalence (STE) diagnostic -- the US analog to the PEP725 case study.
#
# Produces data/data_npn.rds: one row per species x site x year with the response
# (leaf-out day-of-year), site coordinates, and a spring-temperature covariate
# decomposed into spatial / temporal / residual components + a one-year lag.
#
# Response  = "Breaking leaf buds" onset DOY (phenophase 373), from rnpn.
# Covariate = mean PRISM tmean over the pre-season window (Jan-Mar), extracted at
#             site coordinates from the monthly .bil rasters already in
#             data/prismdata (1981-2024). Read directly -- no re-download.

library(tidyverse)
library(data.table)
library(terra)
library(rnpn)

request_source <- "bsen3@wisc.edu" # NPN honor-system self-identification

# All deciduous broadleaf species at leaf-out ("Breaking leaf buds", phenophase
# 371 or 373 depending on functional group); the coverage filter below keeps the
# well-sampled ones as the diagnostic's taxa.
leafout_phases <- c(371, 373)

# Pre-season warmth window and QC.
preseason_months <- 1:3 # Jan-Mar mean tmean = spring temperature
doy_min <- 1
doy_max <- 250
max_days_since_no <- 14 # onset precision: <= 14 days since the prior "no"
min_year <- 1999L # dense Nature's Notebook era (within PRISM 1981-2024)
min_years_site <- 5 # site needs >= this many years
min_sites_sp <- 5 # species needs >= this many qualifying sites
prism_root <- "data/prismdata"


# Load leaf-out observations (cached bulk download) ------------------------
# data/npn_raw_leafout.rds = site phenometrics for all deciduous broadleaf
# species (npn_download_site_phenometrics); downloaded once, cached here.

cache <- "data/npn_raw_leafout.rds"
if (file.exists(cache)) {
  obs <- readRDS(cache)
} else {
  decid <- npn_species() %>%
    filter(functional_type == "Deciduous broadleaf") %>%
    pull(species_id)
  obs <- npn_download_site_phenometrics(
    request_source = request_source, years = as.character(min_year:2024),
    species_ids = decid, phenophase_ids = leafout_phases
  )
  saveRDS(obs, cache)
}

phen <- obs %>%
  filter(
    mean_first_yes_doy >= doy_min, mean_first_yes_doy <= doy_max,
    is.na(mean_numdays_since_prior_no) | mean_numdays_since_prior_no <= max_days_since_no,
    !is.na(longitude), !is.na(latitude)
  ) %>%
  group_by(species = common_name, site = site_id, year = mean_first_yes_year) %>%
  summarise(
    day = mean(mean_first_yes_doy),
    lat = first(latitude), lon = first(longitude),
    elev = first(elevation_in_meters),
    .groups = "drop"
  )
phen$elev[is.na(phen$elev)] <- 0

# Keep species with enough well-sampled sites (>= min_years_site years).
site_ok <- phen %>%
  group_by(species, site) %>%
  summarise(nyr = n_distinct(year), .groups = "drop") %>%
  filter(nyr >= min_years_site)
sp_ok <- site_ok %>% count(species) %>% filter(n >= min_sites_sp)
phen <- phen %>%
  semi_join(filter(site_ok, species %in% sp_ok$species), by = c("species", "site"))


# Spring-temperature covariate from PRISM ---------------------------------

stations <- distinct(phen, site, lon, lat)
need_years <- sort(unique(c(phen$year, phen$year - 1L)))
need_years <- need_years[need_years >= 1981L] # PRISM availability floor (keeps 1998 lag)

#' Mean PRISM tmean over the pre-season months at each site, per year.
#' Reads the monthly .bil rasters directly from data/prismdata.
get_spring_temp <- function(stations, years, months, root) {
  tif <- function(y, m) {
    sprintf("%s/prism_tmean_us_25m_%d%02d/prism_tmean_us_25m_%d%02d.bil", root, y, m, y, m)
  }
  # one layer per year = mean tmean across the pre-season months
  yr_layers <- lapply(years, function(y) {
    fs <- vapply(months, function(m) tif(y, m), character(1))
    fs <- fs[file.exists(fs)]
    if (length(fs) == 0) return(NULL)
    terra::mean(terra::rast(fs))
  })
  ok <- !vapply(yr_layers, is.null, logical(1))
  yr_layers <- yr_layers[ok]
  years <- years[ok]
  r <- terra::rast(yr_layers)

  pts <- terra::vect(as.data.frame(stations), geom = c("lon", "lat"), crs = crs(r))
  ex <- terra::extract(r, pts, ID = FALSE)
  colnames(ex) <- as.character(years)
  ex$site <- stations$site
  as.data.table(ex) |>
    melt(id.vars = "site", variable.name = "year", value.name = "spring_temp") |>
    (\(d) d[!is.na(spring_temp)][, year := as.integer(as.character(year))])()
}

clim <- get_spring_temp(stations, need_years, preseason_months, prism_root)

# One-year lag.
clim_lag <- copy(clim)[, year := year + 1L]
setnames(clim_lag, "spring_temp", "spring_temp_lag")
clim <- clim[clim_lag, on = c("site", "year"), nomatch = 0]


# Decompose covariate (spatial / temporal / residual) ---------------------

decomp_vars <- c("spring_temp", "spring_temp_lag")

clim_dec <- as_tibble(clim) %>%
  dplyr::mutate(across(all_of(decomp_vars), ~ scale(., scale = FALSE)[, 1])) %>%
  dplyr::group_by(site) %>%
  dplyr::mutate(across(all_of(decomp_vars), ~ mean(., na.rm = TRUE), .names = "{.col}_spatial")) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(year) %>%
  dplyr::mutate(across(all_of(decomp_vars), ~ mean(., na.rm = TRUE), .names = "{.col}_temporal")) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(across(
    all_of(decomp_vars),
    ~ . - get(paste0(cur_column(), "_spatial")) - get(paste0(cur_column(), "_temporal")),
    .names = "{.col}_residual"
  ))


# Assemble ----------------------------------------------------------------

data_npn <- phen %>%
  inner_join(clim_dec, by = c("site", "year")) %>%
  select(
    species, site, year, day, lat, lon, elev,
    all_of(decomp_vars),
    ends_with("_spatial"), ends_with("_temporal"), ends_with("_residual")
  ) %>%
  arrange(species, site, year)

saveRDS(data_npn, "data/data_npn.rds")

cat(
  "Saved data/data_npn.rds:\n ",
  nrow(data_npn), "species-site-years,",
  n_distinct(data_npn$species), "species,",
  n_distinct(data_npn$site), "sites,",
  "years", paste(range(data_npn$year), collapse = "-"), "\n"
)
print(count(data_npn, species, name = "site_years"))
