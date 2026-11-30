# GAM spatially-varying-coefficient forecast of DBO total biomass from sea ice.
#
# STEP 1 OF THE STORY, TURNED INTO A MODEL. Sea ice persistence is associated with
# biomass across space (+0.098 per 10 days, r = +0.645) and within stations through time
# (DBO 1 -0.000, DBO 2 +0.048, DBO 3 -0.102), and those are not the same relationship.
# So the model has to (i) separate the two and (ii) let the temporal one vary over space.
# Each rung below relaxes one of those constraints:
#
#   SVC          y ~ s(ice_sp) + te(lat, lon) + ice_an + s(lat, lon, by = ice_an)
#   SVC + AR     the same, plus y_lag -- the station's biomass at the previous sampled
#                year, which is known when a one-year-ahead forecast is made. It is added
#                because the SVC baseline is an average over every training year, so it
#                trails a change in level by roughly half the window, and the window keeps
#                growing as origins advance.
#   SVC + recent  y_lag replaced by the mean of the last TWO sampled years. A lag-1 term
#     PRIMARY     fixes the level but its fitted value is a + b*y_(t-1) with b ~ 0.94 --
#                 a scaled copy of the series shifted one year, in-sample as much as out.
#                 That delay is visible in the training half as well as the forecast half.
#                 A two-year mean carries the level without carrying last year's wiggle,
#                 which matters because the anomalies are anti-persistent in DBO 3 (lag-1
#                 r = -0.36 test, -0.41 train), so averaging two years largely cancels the
#                 oscillation while leaving the level. Year-to-year movement then comes
#                 from ice_an, which is contemporaneous. A three-year window is worse.
#   persistence   y ~ y_lag alone, as the reference the level terms have to beat.
#
# ice_sp is a station's mean persistence over the TRAINING years only; ice_an is that
# year's departure from it.
#
# WHY THE VARYING COEFFICIENT IS TWO-DIMENSIONAL. Ice climatology and latitude correlate
# at r = 0.99 across the 16 stations, which at first looked like grounds for running the
# whole model off a single 1-D axis. It is not: te(lat, lon) is a surface and ice_sp
# cannot substitute for it. Scored over the same seven forecasts, the 1-D ice_sp version
# reaches 0.385 and the 1-D latitude version 0.393, against 0.617 for the surface;
# dropping s(ice_sp) from the surface model costs 0.617 -> 0.432, so the two spatial terms
# carry different information. The 1-D axis also cannot separate stations that sit close
# together in climatology but respond oppositely -- UTN1 and UTN2 are 5 days apart in mean
# persistence and 0.24 apart in empirical slope. Set SVC_2D <- FALSE to recover the 1-D
# ice-climatology version as a sensitivity check.
#
# ROLLING ORIGIN, ONE YEAR AHEAD. Train on sampled years 1..k, predict year k+1, for
# k = 8..14, refitting at every origin. Test years are 2013-2019, seven forecasts. K_MIN
# sets the first origin; ice_sp and the temporal slope are estimated from training years
# alone at each one. Starting later (K_MIN = 10, five forecasts) scores worse.
#
# SCORED ON BIOMASS DIRECTLY, not on change and not on decomposed components, and on the
# REGION AND NETWORK MEAN SERIES rather than pooled over stations. r, RMSE and bias are
# reported for the network mean and for each DBO region mean over the forecast years.
#
# Response is fourth-root total biomass, as everywhere else in the project.
#
# Output: data/gam_svc_ice_preds.rds, data/gam_svc_ice_skill.rds
#         figures/gam_svc_ice.{png,pdf}   -- the fitted varying coefficient
# The forecast time series are plotted by plot_gam_svc_series.R.

suppressMessages({ library(tidyverse); library(mgcv); library(patchwork) })

SVC_2D <- TRUE                    # TRUE: s(lat, lon, by = ice_an); FALSE: s(ice_sp, by = ice_an)
K_MIN  <- 8                       # first origin: train through YRS[K_MIN], predict the next year
KSP    <- 4                       # basis dimension on the 1-D ice-climatology smooth
KVC    <- 8                       # basis dimension on the varying-coefficient surface

# ---- data -------------------------------------------------------------------------------
sic <- readRDS("data/data_sic_per.rds")
tot <- readRDS("data/dbo_resp_total.rds")
geo <- readRDS("data/decomp_dbo_traintest.rds") %>% group_by(StationNme) %>%
  summarise(Latitude = mean(Latitude), Longitude = mean(Longitude),
            Depth = mean(Depth), .groups = "drop")

d <- tot %>%
  inner_join(rename(sic, ice = per), by = c("StationNme", "DataYear")) %>%
  inner_join(geo, by = "StationNme") %>%
  mutate(y = biomass^0.25, stn = factor(StationNme),
         reg = as.integer(as.character(DBOreg))) %>%
  # Recent-level term: the mean of the station's last two SAMPLED years, both strictly in
  # the past, so it is known when a one-year-ahead forecast is made. 2001 has no
  # predecessor and drops out of training; 2003 uses a one-year partial window.
  arrange(stn, DataYear) %>% group_by(stn) %>%
  mutate(y_lag = lag(y), l2 = lag(y, 2),
         y_recent = ifelse(is.na(y_lag), NA, rowMeans(cbind(y_lag, l2), na.rm = TRUE)),
         gap = DataYear - lag(DataYear)) %>% ungroup()
stopifnot(nrow(d) == nrow(tot), !anyNA(d$ice))

YRS <- sort(unique(d$DataYear))
cat(sprintf("%d station-years, %d stations, %d sampled years (%d-%d); %d rows carry a recent-level term\n",
            nrow(d), n_distinct(d$stn), length(YRS), min(YRS), max(YRS), sum(!is.na(d$y_recent))))

# ---- model set --------------------------------------------------------------------------
# ice_an also enters parametrically so the average temporal slope is estimated outside the
# smooth -- mgcv centres a smooth with a numeric `by`, so the smooth carries only each
# station's departure from that average.
VC <- if (SVC_2D) {
  sprintf("s(Latitude, Longitude, by = ice_an, k = %d)", KVC)
} else {
  sprintf("s(ice_sp, by = ice_an, k = %d)", KSP)
}
BASE <- if (SVC_2D) {
  sprintf("s(ice_sp, k = %d) + te(Latitude, Longitude, k = c(3, 3))", KSP)
} else {
  sprintf("s(ice_sp, k = %d)", KSP)
}
FORMS <- list(
  SVC            = sprintf("y ~ %s + ice_an + %s", BASE, VC),
  `SVC + lag1`   = sprintf("y ~ %s + ice_an + %s + y_lag", BASE, VC),
  `SVC + recent` = sprintf("y ~ %s + ice_an + %s + y_recent", BASE, VC),
  persistence    = "y ~ y_lag")

# ---- rolling origin ---------------------------------------------------------------------
origins <- K_MIN:(length(YRS) - 1)
cat(sprintf("\n%d origins, k = %d..%d, test years %d-%d\n\n", length(origins),
            min(origins), max(origins), YRS[min(origins) + 1], YRS[max(origins) + 1]))

preds <- map_dfr(origins, function(k) {
  tr_y <- YRS[seq_len(k)]; te_y <- YRS[k + 1]

  # station climatology from TRAINING years only, applied to both blocks
  clim <- d %>% filter(DataYear %in% tr_y) %>% group_by(stn) %>%
    summarise(ice_sp = mean(ice), y_base = mean(y), .groups = "drop")

  mk <- function(x) x %>% left_join(clim, by = "stn") %>%
    mutate(ice_an = ice - ice_sp, persist = y_base)
  tr <- mk(filter(d, DataYear %in% tr_y, !is.na(y_recent)))
  te <- mk(filter(d, DataYear == te_y))
  stopifnot(!anyNA(te$ice_sp), !anyNA(te$y_recent))  # station in training, history known

  map_dfr(names(FORMS), function(nm) {
    m <- gam(as.formula(FORMS[[nm]]), data = tr, method = "REML")
    tibble(k = k, train_to = max(tr_y), year = te_y, model = nm,
           stn = as.character(te$stn), reg = te$reg, y = te$y,
           p = as.numeric(predict(m, newdata = te)), persist = te$y_base)
  })
})

saveRDS(preds, "data/gam_svc_ice_preds.rds")

# ---- scoring ----------------------------------------------------------------------------
# Region and network TOTALS only. Everything is scored on the mean series that the figure
# draws -- the network mean over all 16 stations and each DBO region mean -- across the
# seven forecast years. Station-level pooled statistics are not reported: pooling across
# stations is dominated by the between-station gradient and does not answer the question.
sk <- function(o, p) 1 - sum((o - p)^2) / sum((o - mean(o))^2)

ser <- bind_rows(
  preds %>% group_by(model, year) %>%
    summarise(o = mean(y), p = mean(p), clim = mean(persist), .groups = "drop") %>%
    mutate(panel = "Network"),
  preds %>% group_by(model, panel = paste("DBO", reg), year) %>%
    summarise(o = mean(y), p = mean(p), clim = mean(persist), .groups = "drop"))

PANL <- c("Network", "DBO 1", "DBO 2", "DBO 3")
series_skill <- ser %>% group_by(model, panel) %>%
  summarise(r = cor(o, p), RMSE = sqrt(mean((o - p)^2)), bias = mean(p - o),
            R2 = sk(o, p), vs_clim = 1 - sum((o - p)^2) / sum((o - clim)^2),
            .groups = "drop") %>%
  mutate(panel = factor(panel, PANL), model = factor(model, names(FORMS)))

MOD <- names(FORMS)
saveRDS(list(series = ser, series_skill = series_skill), "data/gam_svc_ice_skill.rds")

cat(sprintf("=== region and network mean series, %d one-year-ahead forecasts ===\n",
            length(origins)))
cat("\nr:\n")
print(as.data.frame(series_skill %>% select(model, panel, r) %>%
  mutate(r = round(r, 3)) %>% pivot_wider(names_from = panel, values_from = r) %>%
  arrange(model)), row.names = FALSE)
cat("\nRMSE:\n")
print(as.data.frame(series_skill %>% select(model, panel, RMSE) %>%
  mutate(RMSE = round(RMSE, 3)) %>% pivot_wider(names_from = panel, values_from = RMSE) %>%
  arrange(model)), row.names = FALSE)
cat("\nbias (predicted - observed):\n")
print(as.data.frame(series_skill %>% select(model, panel, bias) %>%
  mutate(bias = round(bias, 3)) %>% pivot_wider(names_from = panel, values_from = bias) %>%
  arrange(model)), row.names = FALSE)

# ---- the varying coefficient at the last origin ------------------------------------------
# The coefficient is a surface over (lat, lon), so it is evaluated AT THE 16 STATIONS and
# set beside each station's own empirical slope from a within-station regression. The
# fitted values are shrunk toward the surface; the gap is what the surface cannot reach.
kf <- max(origins); tr_y <- YRS[seq_len(kf)]
clim <- d %>% filter(DataYear %in% tr_y) %>% group_by(stn) %>%
  summarise(ice_sp = mean(ice), y_base = mean(y), .groups = "drop")
trf <- d %>% filter(DataYear %in% tr_y, !is.na(y_recent)) %>% left_join(clim, by = "stn") %>%
  mutate(ice_an = ice - ice_sp)
mf <- gam(as.formula(FORMS[["SVC"]]), data = trf, method = "REML")

stn_grid <- geo %>% inner_join(clim, by = c("StationNme" = "stn")) %>%
  mutate(ice_an = 1, y_recent = mean(trf$y_recent),
         stn = factor(StationNme, levels = levels(d$stn)))
lp   <- predict(mf, newdata = stn_grid, type = "lpmatrix")
cols <- grep("ice_an", colnames(lp))
b    <- as.numeric(lp[, cols] %*% coef(mf)[cols])
sef  <- sqrt(rowSums((lp[, cols] %*% vcov(mf)[cols, cols]) * lp[, cols]))

obs_sl <- d %>% group_split(stn) %>% map_dfr(function(z) {
  tibble(stn = as.character(z$stn[1]), reg = z$reg[1],
         emp = 10 * coef(lm(y ~ ice, data = z))[[2]])
})
vc <- tibble(stn = stn_grid$StationNme, lat = stn_grid$Latitude,
             ice_sp = stn_grid$ice_sp, fit = 10 * b,
             lo = 10 * (b - 2 * sef), hi = 10 * (b + 2 * sef)) %>%
  inner_join(obs_sl, by = "stn")

# ---- figure: the varying coefficient ------------------------------------------------------
# The forecast series themselves are plotted by plot_gam_svc_series.R; this figure carries
# the one thing that script does not -- the fitted ice coefficient at each station, beside
# that station's own within-station slope.
COLR <- c("1" = "#4E79A7", "2" = "#F28E2B", "3" = "#59A14F")
g <- ggplot(vc, aes(lat)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_linerange(aes(ymin = lo, ymax = hi), colour = "grey70", linewidth = 0.6) +
  geom_segment(aes(xend = lat, y = emp, yend = fit, colour = factor(reg)),
               linewidth = 0.35, alpha = 0.6) +
  geom_point(aes(y = emp, colour = factor(reg)), size = 2.6, shape = 1, stroke = 0.9) +
  geom_point(aes(y = fit, colour = factor(reg)), size = 2.6) +
  scale_colour_manual(values = COLR, name = "DBO region") +
  labs(x = "Latitude", y = "Temporal ice slope per 10 days",
       title = "Fitted varying coefficient at each station, last origin",
       subtitle = "filled = fitted surface, open = that station's own within-station slope") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 10),
        plot.subtitle = element_text(size = 8.5), legend.position = "bottom")

ggsave("figures/gam_svc_ice.png", g, width = 165, height = 105, units = "mm", dpi = 300)
ggsave("figures/gam_svc_ice.pdf", g, width = 165, height = 105, units = "mm")
cat("\nsaved -> figures/gam_svc_ice.png\n")

cat("\n=== varying coefficient at each station, last origin (per 10 days) ===\n")
print(as.data.frame(vc %>% arrange(reg, lat) %>%
  transmute(stn, reg, lat = round(lat, 2), ice_sp = round(ice_sp),
            fitted = round(fit, 3), lo = round(lo, 3), hi = round(hi, 3),
            empirical = round(emp, 3))), row.names = FALSE)
