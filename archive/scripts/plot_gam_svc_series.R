# SVC observed and predicted biomass across the whole record, training through test.
#
# Four panels: the network mean over all 16 stations, then each DBO region. Fourth-root
# total biomass, not decomposed components.
#
# THE PREDICTED LINE IS TWO DIFFERENT QUANTITIES, split by the dashed rule.
#   2001-2012  fitted values of the SVC fitted to exactly those years -- the first rolling
#              origin. In-sample.
#   2013-2019  the seven one-year-ahead forecasts. Each point comes from its own model:
#              the 2015 point from a fit through 2014, the 2016 point from a fit through
#              2015, and so on.
#
# Each panel carries the observed-predicted correlation r and RMSE, for the two halves
# separately, computed on the region-mean series that is drawn.
#
# 2002 and 2008-2010 were not sampled, so both lines break there.
#
# Model (from fit_gam_svc_ice.R):
#   y ~ s(ice_sp) + te(Latitude, Longitude) + ice_an + s(Latitude, Longitude, by = ice_an)
# Ice only -- no autoregressive or recent-level term. 2001 still drops from the training
# half because the shared data frame carries the lag columns; both lines start at 2003.
#
# Reads data/gam_svc_ice_preds.rds for the forecasts and refits the first origin for the
# training half.
# Output: figures/gam_svc_series.{png,pdf}

suppressMessages({ library(tidyverse); library(mgcv) })

OBS <- "grey15"; PRD <- "#DD9100"
KSP <- 4; KVC <- 8; K_MIN <- 8

# ---- data, matching fit_gam_svc_ice.R ---------------------------------------------------
sic <- readRDS("data/data_sic_per.rds")
tot <- readRDS("data/dbo_resp_total.rds")
geo <- readRDS("data/decomp_dbo_traintest.rds") %>% group_by(StationNme) %>%
  summarise(Latitude = mean(Latitude), Longitude = mean(Longitude), .groups = "drop")

d <- tot %>%
  inner_join(rename(sic, ice = per), by = c("StationNme", "DataYear")) %>%
  inner_join(geo, by = "StationNme") %>%
  mutate(y = biomass^0.25, stn = factor(StationNme),
         reg = as.integer(as.character(DBOreg)), year = DataYear) %>%
  arrange(stn, year) %>% group_by(stn) %>%
  mutate(y_lag = lag(y), l2 = lag(y, 2),
         y_recent = ifelse(is.na(y_lag), NA, rowMeans(cbind(y_lag, l2), na.rm = TRUE))) %>%
  ungroup()
YRS <- sort(unique(d$year))
tr_y <- YRS[seq_len(K_MIN)]

# ---- training half: fit the first origin and take its fitted values ---------------------
clim <- d %>% filter(year %in% tr_y) %>% group_by(stn) %>%
  summarise(ice_sp = mean(ice), y_base = mean(y), .groups = "drop")
tr <- d %>% filter(year %in% tr_y, !is.na(y_recent)) %>% left_join(clim, by = "stn") %>%
  mutate(ice_an = ice - ice_sp)
m0 <- gam(y ~ s(ice_sp, k = KSP) + te(Latitude, Longitude, k = c(3, 3)) + ice_an +
            s(Latitude, Longitude, by = ice_an, k = KVC),
          data = tr, method = "REML")
train_p <- tr %>% mutate(p = as.numeric(fitted(m0)), block = "training") %>%
  select(year, reg, y, p, block)

# ---- test half: the rolling one-year-ahead forecasts ------------------------------------
test_p <- readRDS("data/gam_svc_ice_preds.rds") %>% filter(model == "SVC") %>%
  transmute(year, reg, y, p, block = "forecast")

both <- bind_rows(train_p, test_p)
stopifnot(nrow(both) == nrow(d) - sum(is.na(d$y_recent)))   # 2001 has no history

# ---- panels ------------------------------------------------------------------------------
PAN <- c("Network", "DBO 1", "DBO 2", "DBO 3")
ser <- bind_rows(
  both %>% group_by(year, block) %>%
    summarise(Observed = mean(y), Predicted = mean(p), .groups = "drop") %>%
    mutate(panel = "Network"),
  both %>% group_by(panel = paste("DBO", reg), year, block) %>%
    summarise(Observed = mean(y), Predicted = mean(p), .groups = "drop")) %>%
  mutate(panel = factor(panel, PAN))

sk <- ser %>% group_by(panel, block) %>%
  summarise(R2 = 1 - sum((Observed - Predicted)^2) / sum((Observed - mean(Observed))^2),
            r = cor(Observed, Predicted),
            RMSE = sqrt(mean((Observed - Predicted)^2)), .groups = "drop")
lab <- sk %>%
  mutate(t = sprintf("%-8s r %+.2f   RMSE %.3f",
                     ifelse(block == "training", "fit", "forecast"), r, RMSE)) %>%
  group_by(panel) %>%
  summarise(lab = paste(t[block == "training"], t[block == "forecast"], sep = "\n"),
            .groups = "drop")

BOUND <- (max(tr_y) + min(test_p$year)) / 2
plt <- ser %>% complete(panel, year = min(YRS):max(YRS)) %>%
  pivot_longer(c(Observed, Predicted), names_to = "series", values_to = "v")

g <- ggplot(plt, aes(year, v, colour = series)) +
  geom_vline(xintercept = BOUND, linetype = "22", colour = "grey45", linewidth = 0.4) +
  geom_line(linewidth = 0.85, na.rm = TRUE) +
  geom_point(size = 1.9, na.rm = TRUE) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = 0, vjust = 1.25, size = 2.2, colour = "grey25", lineheight = 1.2,
            family = "mono", nudge_x = 0.4) +
  facet_wrap(~ panel, nrow = 2, scales = "free_y") +
  scale_colour_manual(values = c(Observed = OBS, Predicted = PRD), name = NULL) +
  scale_x_continuous(breaks = seq(2002, 2018, 4)) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.22))) +
  labs(x = NULL, y = "Fourth-root total biomass") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        legend.position = "bottom")

ggsave("figures/gam_svc_series.png", g, width = 190, height = 140, units = "mm", dpi = 300)
ggsave("figures/gam_svc_series.pdf", g, width = 190, height = 140, units = "mm")
cat("saved -> figures/gam_svc_series.png\n\n")

cat("=== region-mean series, each half ===\n")
print(as.data.frame(sk %>% transmute(panel, block, R2 = round(R2, 3),
                                     r = round(r, 3), RMSE = round(RMSE, 3))), row.names = FALSE)

cat("\n=== the series ===\n")
print(as.data.frame(ser %>% arrange(panel, year) %>%
  transmute(panel, year, block, observed = round(Observed, 3),
            predicted = round(Predicted, 3), error = round(Predicted - Observed, 3))),
  row.names = FALSE)
