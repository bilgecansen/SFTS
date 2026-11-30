# Time-series-only SVC: predict each station's departure from its 2001-2012 baseline.
#
# WHY THE SPATIAL TERMS ARE GONE. Step 1 established that the ice-biomass relationship is
# +0.098 per 10 days across stations and -0.102 within DBO 3 stations through time. Every
# level failure in the earlier models traces to the spatial term: a fall in ice is read as
# a move down the spatial gradient, which predicts less biomass, and DBO 3's biomass rose.
# Applying each slope to the observed between-block ice change:
#
#   region   d ice    spatial slope gives   temporal slope gives   observed
#   DBO 1    -46.8         -0.460                 +0.001            -0.137
#   DBO 2    -30.5         -0.300                 -0.146            -0.275
#   DBO 3    -26.9         -0.265                 +0.274            +0.608
#
# The temporal slopes have the right sign in all three regions. So the spatial gradient is
# differenced out of both sides rather than modelled, and only the temporal relationship
# is used.
#
# THE TARGET keeps the 2013 step. Baselines are fixed at the 2001-2012 station means and
# never updated, for every row and every origin:
#
#   anom_it   = y_it   - mean(y_i,  2001-2012)
#   ice_an_it = ice_it - mean(ice_i, 2001-2012)
#
# so the test years still carry the level change that has to be predicted (DBO 3 about
# +0.6, DBO 1 -0.14, DBO 2 -0.28). Centring per block, as the component decomposition
# does, would delete exactly that. A baseline that updated with the rolling origin would
# shrink the target as post-2013 years entered it, making later origins quietly easier;
# fixing it keeps the predicted quantity identical across origins.
#
# MODEL. Position enters only to index the varying coefficient, never as a baseline:
#
#   anom ~ ice_an + s(Latitude, Longitude, by = ice_an)
#
# In the first origin the training anomalies are mean-zero per station by construction, so
# the coefficient is identified purely from within-station temporal variation. At later
# origins the training block contains post-2013 rows whose anomalies are large, and the
# model can learn from those.
#
# ROLLING ORIGIN, one year ahead, k = 8..14, test years 2013-2019, refitting each time.
# Scored on the region and network mean ANOMALY series with r and RMSE.
#
# Output: data/gam_anomaly_preds.rds, figures/gam_anomaly_series.{png,pdf}

suppressMessages({ library(tidyverse); library(mgcv) })

K_MIN <- 8; KVC <- 8
OBS <- "grey15"; PRD <- "#DD9100"
PAN <- c("Network", "DBO 1", "DBO 2", "DBO 3")

sic <- readRDS("data/data_sic_per.rds")
tot <- readRDS("data/dbo_resp_total.rds")
geo <- readRDS("data/decomp_dbo_traintest.rds") %>% group_by(StationNme) %>%
  summarise(Latitude = mean(Latitude), Longitude = mean(Longitude), .groups = "drop")

d <- tot %>%
  inner_join(rename(sic, ice = per), by = c("StationNme", "DataYear")) %>%
  inner_join(geo, by = "StationNme") %>%
  mutate(y = biomass^0.25, stn = factor(StationNme),
         reg = as.integer(as.character(DBOreg)), year = DataYear)
stopifnot(nrow(d) == nrow(tot))
YRS <- sort(unique(d$year))
BASE_YRS <- YRS[seq_len(K_MIN)]                       # 2001-2012, fixed

# ---- fixed baselines --------------------------------------------------------------------
bl <- d %>% filter(year %in% BASE_YRS) %>% group_by(stn) %>%
  summarise(y0 = mean(y), ice0 = mean(ice), .groups = "drop")
d <- d %>% left_join(bl, by = "stn") %>% mutate(anom = y - y0, ice_an = ice - ice0)
stopifnot(!anyNA(d$anom))

cat(sprintf("baseline period %d-%d, %d stations\n", min(BASE_YRS), max(BASE_YRS), nrow(bl)))
cat("\nobserved anomaly from the 2001-2012 baseline, region means:\n")
print(as.data.frame(d %>% group_by(reg, year) %>% summarise(a = round(mean(anom), 3),
                                                            .groups = "drop") %>%
  pivot_wider(names_from = reg, values_from = a, names_prefix = "DBO")), row.names = FALSE)

# ---- rolling origin ---------------------------------------------------------------------
FORM <- sprintf("anom ~ ice_an + s(Latitude, Longitude, by = ice_an, k = %d)", KVC)
origins <- K_MIN:(length(YRS) - 1)

preds <- map_dfr(origins, function(k) {
  tr <- filter(d, year %in% YRS[seq_len(k)])
  te <- filter(d, year == YRS[k + 1])
  m  <- gam(as.formula(FORM), data = tr, method = "REML")
  tibble(k = k, year = YRS[k + 1], reg = te$reg, stn = as.character(te$stn),
         anom = te$anom, p = as.numeric(predict(m, newdata = te)))
})
saveRDS(preds, "data/gam_anomaly_preds.rds")

# in-sample fit of the first origin, for the training half of the figure
m0 <- gam(as.formula(FORM), data = filter(d, year %in% BASE_YRS), method = "REML")
train_p <- d %>% filter(year %in% BASE_YRS) %>%
  transmute(year, reg, anom, p = as.numeric(fitted(m0)), block = "training")
both <- bind_rows(train_p, transmute(preds, year, reg, anom, p, block = "forecast"))
stopifnot(nrow(both) == nrow(d))

# ---- scoring: region and network mean anomaly series -------------------------------------
ser <- bind_rows(
  both %>% group_by(year, block) %>%
    summarise(Observed = mean(anom), Predicted = mean(p), .groups = "drop") %>%
    mutate(panel = "Network"),
  both %>% group_by(panel = paste("DBO", reg), year, block) %>%
    summarise(Observed = mean(anom), Predicted = mean(p), .groups = "drop")) %>%
  mutate(panel = factor(panel, PAN))

S <- ser %>% group_by(panel, block) %>%
  summarise(r = cor(Observed, Predicted), RMSE = sqrt(mean((Observed - Predicted)^2)),
            bias = mean(Predicted - Observed), .groups = "drop")

cat("\n=== region and network mean anomaly series ===\n")
print(as.data.frame(S %>% filter(block == "forecast") %>%
  transmute(panel, r = round(r, 3), RMSE = round(RMSE, 3), bias = round(bias, 3))),
  row.names = FALSE)
cat("\n(training half, in-sample)\n")
print(as.data.frame(S %>% filter(block == "training") %>%
  transmute(panel, r = round(r, 3), RMSE = round(RMSE, 3), bias = round(bias, 3))),
  row.names = FALSE)

cat("\n=== forecast years, observed and predicted anomaly ===\n")
print(as.data.frame(ser %>% filter(block == "forecast") %>% arrange(panel, year) %>%
  transmute(panel, year, observed = round(Observed, 3), predicted = round(Predicted, 3))) %>%
  pivot_wider(names_from = panel, values_from = c(observed, predicted)), row.names = FALSE)

# ---- figure --------------------------------------------------------------------------------
lab <- S %>%
  mutate(t = sprintf("%-8s r %+.2f   RMSE %.3f",
                     ifelse(block == "training", "fit", "forecast"), r, RMSE)) %>%
  group_by(panel) %>%
  summarise(lab = paste(t[block == "training"], t[block == "forecast"], sep = "\n"),
            .groups = "drop")
BOUND <- (max(BASE_YRS) + YRS[K_MIN + 1]) / 2
plt <- ser %>% complete(panel, year = min(YRS):max(YRS)) %>%
  pivot_longer(c(Observed, Predicted), names_to = "series", values_to = "v")

g <- ggplot(plt, aes(year, v, colour = series)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.35) +
  geom_vline(xintercept = BOUND, linetype = "22", colour = "grey45", linewidth = 0.4) +
  geom_line(linewidth = 0.85, na.rm = TRUE) + geom_point(size = 1.9, na.rm = TRUE) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = 0, vjust = 1.25, size = 2.2, colour = "grey25", lineheight = 1.2,
            family = "mono", nudge_x = 0.4) +
  facet_wrap(~ panel, nrow = 2, scales = "free_y") +
  scale_colour_manual(values = c(Observed = OBS, Predicted = PRD), name = NULL) +
  scale_x_continuous(breaks = seq(2002, 2018, 4)) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.24))) +
  labs(x = NULL, y = "Biomass anomaly from the 2001-2012 baseline") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        legend.position = "bottom")

ggsave("figures/gam_anomaly_series.png", g, width = 190, height = 145, units = "mm", dpi = 300)
ggsave("figures/gam_anomaly_series.pdf", g, width = 190, height = 145, units = "mm")
cat("\nsaved -> figures/gam_anomaly_series.png\n")
