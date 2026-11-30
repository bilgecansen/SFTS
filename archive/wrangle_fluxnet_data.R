# Wrangle FLUXNET (AmeriFlux, US) monthly data for the space-time equivalence
# (STE) diagnostic.
#
# Produces data/data_fluxnet.rds: one row per tower x month with the response
# (monthly GPP), tower coordinates + IGBP vegetation class, and the direct-causal
# drivers (air temperature, incoming shortwave, VPD, precip) decomposed into
# spatial / temporal / residual components + a one-month lag -- mirroring
# wrangle_bbs_data.R / wrangle_pep725_data.R.
#
# Unlike PEP725, the drivers ship inside the tower files (ONEFlux FLUXMET_MM), so
# there is no separate climate-extraction step. Monthly resolution is used so
# even short tower records give ample within-tower temporal replication.
#
# Input: data/fluxnet_mm/<SITE>.csv  (FLUXMET_MM monthly files, extracted from
#        the FLUXNET-1F v1.3 zips) and data/fluxnet_snapshot.csv (site metadata).

library(tidyverse)
library(data.table)

# Direct-causal drivers (CONTEXT: radiation / temperature / VPD); P_F secondary.
drivers <- c("TA_F", "SW_IN_F", "VPD_F", "P_F")
# Response: nighttime-partitioned reference GPP. Prefer the variable u*-threshold
# version (VUT_REF); some sites only received constant-threshold processing, so
# fall back to CUT_REF to avoid dropping them.
gpp_candidates <- c("GPP_NT_VUT_REF", "GPP_NT_CUT_REF")


# Site metadata (IGBP class + coordinates) --------------------------------

meta <- fread("data/fluxnet_snapshot.csv")[
  , .(site = site_id, igbp, lat = as.numeric(location_lat), lon = as.numeric(location_long))
] |>
  unique(by = "site")


# Read monthly tower files ------------------------------------------------

mm_files <- list.files("data/fluxnet_mm", pattern = "\\.csv$", full.names = TRUE)
stopifnot(length(mm_files) > 0)

read_site <- function(path) {
  site <- str_remove(basename(path), "\\.csv$")
  d <- fread(path, na.strings = c("-9999", "-9999.0", "NA"))
  gcols <- intersect(gpp_candidates, names(d))
  stopifnot(length(gcols) > 0)
  d <- d[, c("TIMESTAMP", ..gcols, ..drivers)]
  # all-missing columns read as logical; coerce so fcoalesce sees matching types
  d[, gpp := do.call(fcoalesce, lapply(gcols, function(c) as.numeric(d[[c]])))]
  d[, (gcols) := NULL]
  d[, site := site]
  d[, year := TIMESTAMP %/% 100L]
  d[, month := TIMESTAMP %% 100L]
  d[]
}

raw <- rbindlist(lapply(mm_files, read_site))
raw <- meta[raw, on = "site"] # attach igbp / lat / lon


# One-month lag of drivers ------------------------------------------------
# Built from a driver-only table (independent of GPP validity) so a lag exists
# whenever the previous month's drivers do, then joined back to the response.

prev_ym <- function(ym) {
  y <- ym %/% 100L
  m <- ym %% 100L
  fifelse(m == 1L, (y - 1L) * 100L + 12L, ym - 1L)
}

drv <- raw[complete.cases(raw[, ..drivers]), c("site", "TIMESTAMP", ..drivers)]
lagdrv <- copy(drv)
lagdrv[, TIMESTAMP := prev_ym(TIMESTAMP)] # shift forward: this row describes the *next* month's lag
setnames(lagdrv, drivers, paste0(drivers, "_lag"))

# response present + contemporaneous drivers present
resp <- raw[!is.na(gpp) & complete.cases(raw[, ..drivers])]
dat <- lagdrv[resp, on = c("site", "TIMESTAMP"), nomatch = 0]

decomp_vars <- c(drivers, paste0(drivers, "_lag"))


# Decompose drivers (spatial / temporal / residual) -----------------------
# time index = TIMESTAMP (YYYYMM): temporal component therefore carries the
# seasonal cycle + interannual variation, exactly the fast direct-causal signal.
# Same decomposition formula as the other case studies.

dat_dec <- as_tibble(dat) %>%
  dplyr::mutate(across(all_of(decomp_vars), ~ scale(., scale = FALSE)[, 1])) %>%
  dplyr::group_by(site) %>%
  dplyr::mutate(across(all_of(decomp_vars), ~ mean(., na.rm = TRUE), .names = "{.col}_spatial")) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(TIMESTAMP) %>%
  dplyr::mutate(across(all_of(decomp_vars), ~ mean(., na.rm = TRUE), .names = "{.col}_temporal")) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(across(
    all_of(decomp_vars),
    ~ . - get(paste0(cur_column(), "_spatial")) - get(paste0(cur_column(), "_temporal")),
    .names = "{.col}_residual"
  ))


# Assemble ----------------------------------------------------------------

data_fluxnet <- dat_dec %>%
  select(
    igbp, site, year, month, TIMESTAMP, gpp, lat, lon,
    all_of(decomp_vars),
    ends_with("_spatial"), ends_with("_temporal"), ends_with("_residual")
  ) %>%
  arrange(igbp, site, TIMESTAMP)

saveRDS(data_fluxnet, "data/data_fluxnet.rds")

cat(
  "Saved data/data_fluxnet.rds:\n ",
  nrow(data_fluxnet), "tower-months,",
  n_distinct(data_fluxnet$site), "towers,",
  n_distinct(data_fluxnet$igbp), "IGBP classes,",
  "months", paste(range(data_fluxnet$TIMESTAMP), collapse = "-"), "\n"
)
print(count(data_fluxnet, igbp, name = "tower_months"))
