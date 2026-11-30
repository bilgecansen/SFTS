# What happens to the TRAINING FIT as years are added, one vintage at a time.
#
# Vintage t is the dynamic model fitted on every year before t, the same sequence of fits the
# rolling forecast uses. Here we look backwards instead of forwards: each vintage's fit to its
# OWN training years, as a time series, so the successive fits can be laid over one another.
#
# OUT-OF-BAG, not in-sample. A random forest's ordinary in-sample predictions reproduce the
# training data almost exactly and would draw a line on top of the observations. Out-of-bag
# predictions -- each row predicted only by the trees that did not draw it -- are the honest
# picture of how well the model fits the period it was trained on.
#
# The question the figure answers: as post-2013 data arrives, does the model absorb it by
# improving, or does one response surface have to straddle two regimes, degrading the fit to
# the early years? The vintages are drawn light to dark, oldest to newest.
#
# Output: figures/dyn_vintage_fit.{png,pdf}, data/dyn_vintage_fit.rds

suppressMessages({ library(tidyverse); library(ranger) })

set.seed(1)
NTREE <- 2000
base <- c("Temp","Salinity","integchla","sedchla","Ammonia","Phosphate",
          "NiTriTra","Silicate","phigte5","TOC","cn")
TERMS <- c("Depth", base)
FRM <- as.formula(paste("y ~", paste(TERMS, collapse = " + ")))

env <- readRDS("data/decomp_dbo_traintest.rds") %>% select(-DBOreg)
tot <- readRDS("data/dbo_resp_total.rds")
d <- inner_join(tot, env, by = c("StationNme", "DataYear")) %>%
  transmute(stn = StationNme, reg = as.integer(as.character(DBOreg)), year = DataYear, set,
            y = biomass^0.25, across(all_of(TERMS)))
stopifnot(nrow(d) == nrow(tot), !anyNA(d))

te <- filter(d, set == "test")
YRS <- sort(unique(te$year))
BOUND <- (max(filter(d, set == "train")$year) + min(YRS)) / 2

fit_oob <- function(t) {
  trn <- filter(d, year < t)
  m <- ranger(FRM, data = trn, num.trees = NTREE, seed = 1, num.threads = 0)
  stopifnot(!anyNA(m$predictions))
  tibble(vintage = t, stn = trn$stn, reg = trn$reg, year = trn$year,
         y = trn$y, p = m$predictions)
}
F <- map_dfr(YRS, fit_oob)
saveRDS(F, "data/dyn_vintage_fit.rds")

PAN <- c("Network", paste("DBO", sort(unique(d$reg))))
ser <- bind_rows(
  F %>% group_by(vintage, year) %>%
    summarise(Observed = mean(y), Fit = mean(p), .groups = "drop") %>% mutate(panel = "Network"),
  F %>% group_by(vintage, panel = paste("DBO", reg), year) %>%
    summarise(Observed = mean(y), Fit = mean(p), .groups = "drop")) %>%
  mutate(panel = factor(panel, PAN))

obs <- ser %>% filter(vintage == max(YRS)) %>% select(panel, year, Observed)
obs_all <- d %>% group_by(year) %>% summarise(Observed = mean(y), .groups = "drop") %>%
  mutate(panel = "Network") %>%
  bind_rows(d %>% group_by(panel = paste("DBO", reg), year) %>%
              summarise(Observed = mean(y), .groups = "drop")) %>%
  mutate(panel = factor(panel, PAN))

g <- ggplot(ser, aes(year, Fit, colour = vintage, group = vintage)) +
  geom_vline(xintercept = BOUND, linetype = "22", colour = "grey45", linewidth = 0.4) +
  geom_line(data = obs_all, aes(year, Observed), inherit.aes = FALSE,
            colour = "grey15", linewidth = 1.0) +
  geom_point(data = obs_all, aes(year, Observed), inherit.aes = FALSE,
             colour = "grey15", size = 1.5) +
  geom_line(linewidth = 0.6, alpha = 0.9) +
  facet_wrap(~ panel, nrow = 2, scales = "free_y") +
  scale_colour_viridis_c(option = "plasma", end = 0.85, name = "Vintage",
                         breaks = YRS, guide = guide_colourbar(barwidth = 12, barheight = 0.5)) +
  scale_x_continuous(breaks = seq(2002, 2018, 4)) +
  labs(x = NULL, y = "Fourth-root total biomass",
       title = "Out-of-bag training fit by vintage, dynamic model, total biomass",
       subtitle = "black = observed; dashed rule marks the 2013 test-block boundary") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 10),
        plot.subtitle = element_text(size = 8.5, colour = "grey30"),
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        legend.position = "bottom")

ggsave("figures/dyn_vintage_fit.png", g, width = 190, height = 145, units = "mm", dpi = 300)
ggsave("figures/dyn_vintage_fit.pdf", g, width = 190, height = 145, units = "mm")
cat("saved -> figures/dyn_vintage_fit.png\n\n")

cat("=== each vintage's out-of-bag fit to its own training rows ===\n")
print(as.data.frame(F %>% group_by(vintage) %>%
  summarise(n = n(), years = n_distinct(year), r = cor(y, p),
            RMSE = sqrt(mean((y - p)^2)), bias = mean(p - y), .groups = "drop") %>%
  mutate(across(c(r, RMSE, bias), ~ round(.x, 3)))), row.names = FALSE)

cat("\n=== fit to the PRE-2013 years only, as later data is added ===\n")
print(as.data.frame(F %>% filter(year < min(YRS)) %>% group_by(vintage) %>%
  summarise(n = n(), r = cor(y, p), RMSE = sqrt(mean((y - p)^2)),
            bias = mean(p - y), .groups = "drop") %>%
  mutate(across(c(r, RMSE, bias), ~ round(.x, 3)))), row.names = FALSE)

cat("\n=== fit to the POST-2013 years the vintage has seen ===\n")
print(as.data.frame(F %>% filter(year >= min(YRS)) %>% group_by(vintage) %>%
  summarise(n = n(), r = cor(y, p), RMSE = sqrt(mean((y - p)^2)),
            bias = mean(p - y), .groups = "drop") %>%
  mutate(across(c(r, RMSE, bias), ~ round(.x, 3)))), row.names = FALSE)
