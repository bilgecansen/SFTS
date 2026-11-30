# Supplementary: what the dynamic forest can do when it is shown EVERYTHING.
#
# The canonical analysis holds out 2013-2019, so it is fair to ask whether the models miss the
# post-2012 rise only because they never saw it. This figure removes that question. RF dynamic
# is fitted to all 226 station-years, every regime-change year included, with no holdout at all.
# Predictions are OUT-OF-BAG, so each tree still predicts only the rows it did not draw --
# the most favourable honest estimate available.
#
# WHAT IT SHOWS. Whole-record bias is necessarily near zero: with nothing held out the forest
# centres on the data it was given. Split by period it is not. In 2013-2019 the model still
# over-predicts DBO 2 and under-predicts DBO 3, by errors of opposite sign that cancel in the
# pooled mean, and the same is true of the pure in-sample fit (printed below), where every row
# was seen by every tree. A forest on this covariate set cannot represent the two periods as
# different levels, however much of the change it is shown.
#
# This is a cleaner demonstration than moving the train/test boundary, because there is no
# holdout design left to argue about.
#
# OPTIONAL ICE ARGUMENT. With `ice` the two sea-ice variables are added as ordinary covariates
# -- raw values, since this is the dynamic model -- matching scripts/fit_ladder.R's ice variant:
#   Rscript scripts/plot_dbo_fullfit.R          -> figures/dbo_fullfit_series.{png,pdf}
#   Rscript scripts/plot_dbo_fullfit.R ice      -> figures/dbo_fullfit_series_ice.{png,pdf}
#
# Total biomass only. Covariates, seed and tree count come from scripts/fit_ladder.R, whose
# preparation block is sourced, so the model is the canonical rf_dynamic.
#
# Output: figures/dbo_fullfit_series{,_ice}.{png,pdf}

suppressMessages(library(tidyverse))

ICE2 <- "ice" %in% commandArgs(trailingOnly = TRUE)
STEM <- sprintf("dbo_fullfit_series%s", if (ICE2) "_ice" else "")
ICEV <- c("breakup", "freezeup")

src <- readLines("scripts/fit_ladder.R")
END <- grep("^as_static <- function", src)      # everything above fit_rung() is preparation
stopifnot(length(END) == 1)
eval(parse(text = paste(src[1:END], collapse = "\n")), envir = globalenv())

OBS <- "grey15"; PRD <- "#DD9100"
PAN <- c("Global", "DBO 1", "DBO 2", "DBO 3")

ice <- readRDS("data/data_sic_vars.rds") %>% select(StationNme, DataYear, all_of(ICEV)) %>%
  group_by(StationNme) %>%
  mutate(across(-DataYear, ~ ifelse(is.na(.x), median(.x, na.rm = TRUE), .x))) %>% ungroup()
TERMS <- c(TM$rf_dynamic, if (ICE2) ICEV)

d <- readRDS("data/dbo_resp_total.rds") %>%
  inner_join(select(env_tt, -DBOreg, -any_of(ICEV)), by = c("StationNme", "DataYear")) %>%
  inner_join(ice, by = c("StationNme", "DataYear")) %>%
  transmute(stn = StationNme, reg = as.integer(as.character(DBOreg)), year = DataYear,
            y = RESP(biomass), across(all_of(TERMS)))
stopifnot(!anyNA(d))
cat(sprintf("%d station-years, %d years, %d covariates%s | no holdout\n",
            nrow(d), n_distinct(d$year), length(TERMS),
            if (ICE2) sprintf(" (incl. %s)", paste(ICEV, collapse = " + ")) else ""))

m <- ranger(as.formula(paste("y ~", paste(TERMS, collapse = " + "))), data = d,
            num.trees = NTREE, seed = 1, num.threads = 0)
p <- mutate(d, oob = m$predictions,
            ins = as.numeric(predict(m, data = as.data.frame(d))$predictions))

ser <- bind_rows(
  p %>% group_by(year) %>%
    summarise(Observed = mean(y), Predicted = mean(oob), .groups = "drop") %>%
    mutate(panel = "Global"),
  p %>% group_by(panel = paste("DBO", reg), year) %>%
    summarise(Observed = mean(y), Predicted = mean(oob), .groups = "drop")) %>%
  mutate(panel = factor(panel, PAN))

lab <- ser %>% group_by(panel) %>%
  summarise(lab = sprintf("r %+.2f   RMSE %.3f   bias %+.3f",
                          cor(Observed, Predicted), sqrt(mean((Observed - Predicted)^2)),
                          mean(Predicted) - mean(Observed)), .groups = "drop")

g <- ser %>% complete(panel, year = min(d$year):max(d$year)) %>%
  pivot_longer(c(Observed, Predicted), names_to = "series", values_to = "v") %>%
  ggplot(aes(year, v, colour = series)) +
  geom_line(linewidth = 0.85, na.rm = TRUE) + geom_point(size = 1.9, na.rm = TRUE) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = 0, vjust = 1.4, size = 2.4, colour = "grey25", family = "mono",
            nudge_x = 0.4) +
  facet_wrap(~ panel, nrow = 2, scales = "free_y") +
  scale_colour_manual(values = c(Observed = OBS, Predicted = PRD), name = NULL) +
  scale_x_continuous(breaks = seq(2002, 2018, 4)) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.22))) +
  labs(x = NULL, y = "Mean fourth-root total biomass across stations",
       title = sprintf("Trained 2001-2019 (whole record), out-of-bag, %s ice variables",
                       if (ICE2) "with" else "no")) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 10),
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        legend.position = "bottom")

ggsave(sprintf("figures/%s.png", STEM), g, width = 190, height = 145, units = "mm", dpi = 300)
ggsave(sprintf("figures/%s.pdf", STEM), g, width = 190, height = 145, units = "mm")
cat(sprintf("saved -> figures/%s.png\n\n", STEM))

cat("bias by band and period (mean predicted - mean observed), fourth-root biomass\n")
print(as.data.frame(bind_rows(
  p %>% mutate(period = ifelse(year <= 2012, "2001-2012", "2013-2019")),
  mutate(p, period = "whole record")) %>%
  group_by(period, band = paste("DBO", reg)) %>%
  summarise(observed = round(mean(y), 3), bias_OOB = round(mean(oob) - mean(y), 3),
            bias_in_sample = round(mean(ins) - mean(y), 3), .groups = "drop") %>%
  arrange(match(period, c("whole record", "2001-2012", "2013-2019")))), row.names = FALSE)
