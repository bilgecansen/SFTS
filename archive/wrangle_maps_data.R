library(tidyverse)
library(sp)
library(prism)
library(geodata)
library(foreach)
library(terra)

maps_data <- read.csv("data/Youngflesh_et_al_PNAS_MAPS_data.csv")
colnames(maps_data)[5] <- "long"


# Download and process prism data -----------------------------------------

# Downloads the raw prism rasters into the folder specified above
download_prism <- function(years_to_use = 1981:2023) {
  months <- c(1:12)
  clim_vars <- c("ppt", "tmin", "tmean", "tmax")
  for (month in months) {
    for (clim_var in clim_vars) {
      get_prism_monthlys(
        type = clim_var,
        year = years_to_use,
        mon = month,
        keepZip = F
      )
    }
  }
}

get_prism_data <- function(maps_data) {
  locations <- dplyr::select(maps_data, station, long, lat) %>%
    distinct()
  coordinates(locations) <- c("long", "lat")
  raster::crs(locations) <-
    '+proj=longlat +datum=NAD83 +no_defs +ellps=GRS80 +towgs84=0,0,0'

  # Load the prism data and extract using the bbs locations.
  prism_stacked <- pd_stack(prism_archive_ls())

  extracted <- raster::extract(prism_stacked, locations)
  prism_maps_data <- data.frame(
    site_id = locations$station,
    coordinates(locations),
    extracted
  )
  prism_maps_data <- prism_maps_data %>%
    pivot_longer(
      4:ncol(prism_maps_data),
      names_to = "date",
      values_to = "value",
    ) %>%
    tidyr::extract(
      date,
      c("clim_var", "year", "month"),
      "PRISM_([[:alpha:]]*)_stable_[[:alnum:]]*_([[:digit:]]{4})([[:digit:]]{2})_"
    )

  # Format the data a little
  prism_maps_data$year <- as.numeric(prism_maps_data$year)
  prism_maps_data$month <- as.numeric(prism_maps_data$month)

  # Now return the data as asked for
  return(prism_maps_data)
}

#' Helper function to calculate some of the bioclim variables,
#' like "precip in coldest month"
max_min_combo <- function(vec1, vec2, max = TRUE) {
  # Return the value in vec1 in the position where
  # vec2 is either highest or lowest. But 1st check for na
  # values.
  if (any(is.na(vec1)) | any(is.na(vec2))) {
    return(NA)
  } else if (max) {
    return(vec1[which.max(vec2)])
  } else {
    return(vec1[which.min(vec2)])
  }
}

#' From raw monthly climate values calculate all the bioclim variables.
#' You should not call this directly to load bioclim vars. Instead call
#' get_bioclim_data(). Columns present must be
#' c('year','month','value','clim_var','site_id')

process_bioclim_data <- function(monthly_climate_data) {
  #' Offset the year by 6 months so that the window for calculating
  #' bioclim variables will be July 1 - June 30.
  #' See https://github.com/weecology/bbs-forecasting/issues/114
  monthly_climate_data$year <- with(
    monthly_climate_data,
    ifelse(month %in% 7:12, year + 1, year)
  )

  # Spread out the climate variables ppt, tmean, etc into columns
  monthly_climate_data <- monthly_climate_data %>%
    pivot_wider(names_from = clim_var, values_from = value)

  # Process the quarter ones first.
  quarter_info <- data.frame(
    month = 1:12,
    quarter = c(3, 3, 3, 4, 4, 4, 1, 1, 1, 2, 2, 2)
  )
  bioclim_quarter_data <- monthly_climate_data %>%
    left_join(quarter_info, by = 'month') %>%
    group_by(site_id, year, quarter) %>%
    summarise(precip = sum(ppt), temp = mean(tmean)) %>%
    ungroup() %>%
    group_by(site_id, year) %>%
    summarise(
      bio8 = max_min_combo(temp, precip, max = TRUE),
      bio9 = max_min_combo(temp, precip, max = FALSE),
      bio10 = max(temp),
      bio11 = min(temp),
      bio16 = max(precip),
      bio17 = min(precip),
      bio18 = max_min_combo(precip, temp, max = TRUE),
      bio19 = max_min_combo(precip, temp, max = FALSE)
    ) %>%
    ungroup()

  # Next the yearly ones, joining the quartely ones  back in at the end.
  bioclim_data <- monthly_climate_data %>%
    group_by(site_id, year) %>%
    mutate(monthly_temp_diff = tmax - tmin) %>%
    summarise(
      bio1 = mean(tmean),
      bio2 = mean(monthly_temp_diff),
      bio4 = sd(tmean) * 100,
      bio5 = max_min_combo(tmax, tmean, max = TRUE),
      bio6 = max_min_combo(tmin, tmean, max = FALSE),
      bio12 = sum(ppt),
      bio13 = max(ppt),
      bio14 = min(ppt),
      bio15 = 100 * sd(ppt) / mean(ppt)
    ) %>%
    ungroup() %>%
    mutate(bio7 = bio5 - bio6, bio3 = (bio2 / bio7) * 100) %>%
    full_join(bioclim_quarter_data, by = c('site_id', 'year'))

  bioclim_data_lag <- bioclim_data %>%
    mutate(year = year + 1) %>%
    rename_with(~ paste0(.x, "_lag", recycle0 = TRUE), starts_with("bio"))

  bioclim_data <- left_join(
    bioclim_data,
    bioclim_data_lag,
    by = c('site_id', 'year')
  )

  return(bioclim_data)
}

##' Run if prism data is not downloaded
##' download_prism()

options(prism.path = "./data/prismdata")
prism_data <- get_prism_data(maps_data) %>%
  process_bioclim_data()

saveRDS(prism_data, "data/data_prism_maps.rds")

# decompose data for RF
## these covariates vary across space and time and we should decompose them
decomp_vars <- colnames(prism_data)[c(-1, -2)]

prism_data_dec <- prism_data %>%
  # center without scaling
  dplyr::mutate(across(all_of(decomp_vars), ~ scale(., scale = FALSE)[, 1])) %>%

  # compute the spatial component
  # (mean by pixel across all years of centered variables)
  dplyr::group_by(site_id) %>%
  dplyr::mutate(across(
    all_of(decomp_vars),
    ~ mean(., na.rm = TRUE),
    .names = "{.col}_spatial"
  )) %>%
  dplyr::ungroup() %>%
  # compute the temporal component
  # (mean by year across all pixels of centered variables)
  dplyr::group_by(year) %>%
  dplyr::mutate(across(
    all_of(decomp_vars),
    ~ mean(., na.rm = TRUE),
    .names = "{.col}_temporal"
  )) %>%
  dplyr::ungroup() %>%

  # compute residual for each site i and year j as centered variable value
  # i,j - spatial mean i - temporal mean j
  dplyr::mutate(across(
    tidyselect::all_of(decomp_vars),
    ~ . -
      get(paste0(cur_column(), "_spatial")) -
      get(paste0(cur_column(), "_temporal")),
    .names = "{.col}_residual"
  )) %>%
  dplyr::arrange(site_id, year)

# Download and process elevation data -------------------------------------

#' Use the raster package to download the average elevation in a 40km radius
#' of each BBS route
get_elev_data <- function(maps_data) {
  dir.create("data/alt", showWarnings = FALSE)
  elevation <- elevation_30s(country = "US", path = "data/alt")[[1]]
  route_locations <- maps_data %>%
    distinct(station, long, lat)
  route_locations$elevs <-
    terra::extract(
      elevation,
      route_locations[, 2:3],
      buffer = 40000,
      fun = mean
    )[, 2] #buffers are in meters
  #route_locations <- as.data.frame(route_locations)
  elev_data <- dplyr::select(route_locations, station, elevs) %>%
    rename("site_id" = "station")

  return(elev_data)
}

elev_data <- get_elev_data(maps_data)

# Combine elevation and prism data
env_data <- full_join(prism_data_dec, elev_data, by = c('site_id'))
saveRDS(env_data, "data/data_env_maps.rds")

# Combine all data --------------------------------------------------------

maps_data2 <- maps_data %>%
  select(sci_name, station, year, njuv, nad, prop_hours, lat, long) %>%
  rename("site_id" = "station") %>%
  left_join(env_data, by = c("site_id", "year"))

saveRDS(maps_data2, "data/data_maps.rds")
