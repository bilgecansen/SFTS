# Decomposed SVC SDM for DBO, fit with mgcv GAMs under leave-one-year-out CV.
#
# Companion to fit_svc_gam_bbs.R. "Taxon" = macroinvertebrate family, population =
# station, response = log biomass. Each variable's spatial + temporal +
# lag_temporal components are fixed; residual + lag_residual get a per-station
# random slope (the spatially varying coefficient) -- lag_spatial dropped. The
# spatial-smooth SVC is not used here because DBO stations lie on a near-1-D
# latitudinal transect. Evaluation is leave-one-year-out CV, as in fit_rf_dbo.R
# (RF decomposed DBO reference: species-wide 0.97, population-level -0.38).
#
# Input: data/data_dbo.rds (from wrangle_dbo_data.R).

library(tidyverse)
library(mgcv)

d <- readRDS("data/data_dbo.rds") %>%
  mutate(StationNme = factor(StationNme), DBOreg = factor(DBOreg))

base <- c("Temp", "Salinity", "integchla", "sedchla", "Ammonia", "Phosphate",
  "NiTriTra", "Silicate", "phigte5", "TOC", "cn")
svc_terms <- c(paste0(base, "_residual"), paste0(base, "_lag_residual")) # 22
fixed <- paste(c(
  paste0(base, "_spatial"), paste0(base, "_temporal"), paste0(base, "_lag_temporal"),
  "Depth", "Latitude", "Longitude", "DBOreg"
), collapse = " + ")
f_re <- as.formula(paste(
  "log(biomass) ~", fixed, "+ s(StationNme, bs='re') +",
  paste(sprintf("s(StationNme, %s, bs='re')", svc_terms), collapse = " + ")
))

min_years <- 5 # station needs >= this many years for a within-station correlation

plcor <- function(dd) {
  dd %>%
    group_by(StationNme) %>%
    filter(n() >= min_years) %>%
    summarise(r = cor(log(biomass), pred), .groups = "drop") %>%
    pull(r) %>%
    median(na.rm = TRUE)
}
swcor <- function(dd) {
  s <- dd %>%
    group_by(StationNme) %>%
    summarise(o = mean(log(biomass)), p = mean(pred), .groups = "drop")
  suppressWarnings(cor(s$o, s$p))
}
gam_fit <- function(dat) {
  tryCatch(suppressWarnings(bam(f_re, data = droplevels(dat), discrete = TRUE, method = "fREML")),
    error = function(e) NULL)
}


# Per-family leave-one-year-out CV ----------------------------------------

families <- unique(d$family)
pb <- txtProgressBar(max = length(families), style = 3)
res <- vector("list", length(families))
for (i in seq_along(families)) {
  fm <- families[i]
  df <- filter(d, family == fm) %>% droplevels()
  setTxtProgressBar(pb, i)

  m_all <- gam_fit(df)
  if (is.null(m_all)) next # over-parameterized for this family's sample
  df$pred <- as.numeric(predict(m_all, df))
  tr_pl <- plcor(df)

  yrs <- sort(unique(df$DataYear))
  oos <- map_dfr(yrs, function(y) {
    tr <- filter(df, DataYear != y)
    te <- filter(df, DataYear == y) %>% filter(StationNme %in% tr$StationNme)
    if (nrow(te) < 1) return(NULL)
    m <- gam_fit(tr)
    if (is.null(m)) return(NULL)
    te$pred <- as.numeric(predict(m, te))
    te
  })
  if (nrow(oos) < min_years) next

  res[[i]] <- tibble(
    family = fm, n_stn = n_distinct(df$StationNme), rows = nrow(df),
    tr_pl = tr_pl, te_sw = swcor(oos), te_pl = plcor(oos)
  )
}
close(pb)
res <- bind_rows(res)
saveRDS(res, "data/svc_gam_dbo_results.rds")


# Summary vs RF Table 1 ---------------------------------------------------

q <- function(x) sprintf("%.2f (%.2f - %.2f)", median(x, na.rm = TRUE),
  quantile(x, 0.05, na.rm = TRUE), quantile(x, 0.95, na.rm = TRUE))

cat("\n\n=== DBO decomposed SVC SDM (mgcv, random slope, LOYO-CV) ===\n")
cat("families estimable:", nrow(res), "/", length(families), "\n\n")
cat(sprintf("%-26s %-20s %-20s\n", "Model", "Species-wide (test)", "Pop-level (test)"))
cat(sprintf("%-26s %-20s %-20s\n", "RF decomposed (Table 1)", "0.97 (0.88-0.99)", "-0.38 (-0.64-0.20)"))
cat(sprintf("%-26s %-20s %-20s\n", "mgcv SVC (random slope)", q(res$te_sw), q(res$te_pl)))
cat("\n--- population-level: TRAIN (in-sample) vs TEST (forecast) ---\n")
cat(sprintf("TRAIN %s   TEST %s\n", q(res$tr_pl), q(res$te_pl)))
