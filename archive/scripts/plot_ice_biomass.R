# The ice-biomass relationship in space and in time, split by period.
#
# STEP 1 OF THE STORY, CORRECTED. The original version of this figure fitted the temporal
# slopes over all 15 years and found them opposite in sign to the spatial slope in DBO 3
# (-0.102 against +0.098 per 10 days). Those slopes are negative only because the post-2013
# years are simultaneously low-ice and high-biomass: the regime shift itself creates the
# negative relationship. Estimated WITHIN 2001-2012 alone, DBO 3's temporal slopes are
# positive (+0.020 to +0.095 by station), the same sign as the spatial gradient.
#
# So the figure now splits both relationships by period. What it shows:
#   SPACE  positive in both periods, +0.053 then +0.130 per 10 days -- the same sign, but
#          the gradient steepens.
#   TIME   DBO 1 stays negative (-0.045 then -0.007), DBO 2 stays positive (+0.020 then
#          +0.018), and DBO 3 FLIPS, +0.050 to -0.029.
# Space-for-time substitution fails here not because space and time disagree in some fixed
# way that could be calibrated, but because the temporal relationship in the region that
# changed is non-stationary: its sign in 2001-2012 is the opposite of what the 2013-2019
# period requires, so no model fitted to the first period can get the second one right.
#
#   a  SPACE  one point per station per period, station means within that period
#   b  TIME   one point per station-year, both axes as anomalies from that station's mean
#             WITHIN THAT PERIOD, so the level shift cannot leak into the slope
#
# Output: figures/dbo_ice_biomass_relationships.{png,pdf}

suppressMessages({ library(tidyverse); library(patchwork) })

PCOL <- c("2001-2012" = "#4E79A7", "2013-2019" = "#E15759")
sic <- readRDS("data/data_sic_per.rds")
tot <- readRDS("data/dbo_resp_total.rds")

d <- tot %>% inner_join(rename(sic, ice = per), by = c("StationNme", "DataYear")) %>%
  mutate(y = biomass^0.25, region = paste("DBO", DBOreg),
         period = ifelse(DataYear < 2013, "2001-2012", "2013-2019"))
stopifnot(nrow(d) == nrow(tot))

# only the correlation goes in the figure; slopes are printed to the console
fmt <- function(m) sprintf("r = %+.2f", sign(coef(m)[2]) * sqrt(summary(m)$r.squared))
th <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        plot.title = element_text(size = 10),
        strip.background = element_rect(fill = "grey95", colour = "grey80"))

# ---- a. SPACE, per period ----------------------------------------------------------------
sp <- d %>% group_by(StationNme, region, period) %>%
  summarise(ice = mean(ice), y = mean(y), .groups = "drop")
sp_lab <- sp %>% group_split(period) %>%
  map_dfr(~ tibble(period = .x$period[1], lab = paste(.x$period[1], fmt(lm(y ~ ice, .x)))))

pa <- ggplot(sp, aes(ice, y, colour = period)) +
  geom_smooth(method = "lm", se = TRUE, formula = y ~ x, linewidth = 0.7,
              alpha = 0.15, show.legend = FALSE) +
  geom_point(size = 2.2) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.4, size = 3.2,
           colour = "grey25", label = paste(sp_lab$lab, collapse = "\n")) +
  scale_colour_manual(values = PCOL, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2.4, alpha = 1))) +
  scale_fill_manual(values = PCOL, guide = "none") +
  labs(x = "Mean sea ice persistence (days)", y = "Mean fourth-root biomass",
       title = "a  SPACE: across stations, means within each period") + th

# ---- b. TIME, per period, anomalies within period ---------------------------------------
tm <- d %>% group_by(StationNme, period) %>%
  mutate(ice_a = ice - mean(ice), y_a = y - mean(y)) %>% ungroup()
tm_lab <- tm %>% group_split(region, period) %>%
  map_dfr(~ tibble(region = .x$region[1], period = .x$period[1],
                   lab = paste(.x$period[1], fmt(lm(y_a ~ ice_a, .x))))) %>%
  group_by(region) %>% summarise(lab = paste(lab, collapse = "\n"), .groups = "drop")

pb <- ggplot(tm, aes(ice_a, y_a, colour = period)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_point(size = 1.4, alpha = 0.75) +
  geom_smooth(method = "lm", se = TRUE, formula = y ~ x, linewidth = 0.7,
              alpha = 0.15, show.legend = FALSE) +
  geom_text(data = tm_lab, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = -0.03, vjust = 1.3, size = 3.0, colour = "grey25", lineheight = 1.2) +
  facet_wrap(~ region, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = PCOL, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2.4, alpha = 1))) +
  scale_fill_manual(values = PCOL, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.24))) +
  labs(x = "Ice anomaly from the station's mean within that period (days)",
       y = "Biomass anomaly",
       title = "b  TIME: within stations, anomalies taken within each period") + th

g <- pa / pb + plot_layout(heights = c(1, 0.95), guides = "collect") &
  theme(legend.position = "bottom")
ggsave("figures/dbo_ice_biomass_relationships.png", g, width = 180, height = 190,
       units = "mm", dpi = 300)
ggsave("figures/dbo_ice_biomass_relationships.pdf", g, width = 180, height = 190,
       units = "mm")
cat("saved -> figures/dbo_ice_biomass_relationships.png\n\n")

cat("=== slopes, fourth-root biomass per 10 days of persistence ===\n")
out <- bind_rows(
  sp %>% group_split(period) %>% map_dfr(function(x) { m <- lm(y ~ ice, x)
    tibble(relationship = "SPACE across stations", region = "all", period = x$period[1],
           slope10 = 10 * coef(m)[2], r = sign(coef(m)[2]) * sqrt(summary(m)$r.squared),
           n = nrow(x)) }),
  tm %>% group_split(region, period) %>% map_dfr(function(x) { m <- lm(y_a ~ ice_a, x)
    tibble(relationship = "TIME within stations", region = x$region[1], period = x$period[1],
           slope10 = 10 * coef(m)[2], r = sign(coef(m)[2]) * sqrt(summary(m)$r.squared),
           n = nrow(x)) }))
print(as.data.frame(out %>% mutate(across(c(slope10, r), ~ round(.x, 3)))), row.names = FALSE)
