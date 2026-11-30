# Single-row violin of the population-level RMSE skill ratio (one point/species),
# four main models. Reference line at 1.0 = the per-population climatology null;
# below 1 means the model beats the flat line. Uses the per-population median
# ratio (ratio_med). Fixed style consistent with the other GAM violins.
library(tidyverse)
library(ggbeeswarm)
theme_set(theme_bw())

res <- readRDS("data/gam_bbs_rmse_results.rds")
model_lv <- c("Static", "Dynamic", "Decomposed", "SVC")
dat <- res %>%
  select(species_id, ends_with("_rm")) %>%
  pivot_longer(-species_id, names_to = "model", values_to = "ratio") %>%
  mutate(model = recode(str_remove(model, "_rm"),
    static = "Static", dynamic = "Dynamic", decomp = "Decomposed", svc = "SVC"),
    model = factor(model, levels = model_lv))

p <- ggplot(dat, aes(x = model, y = ratio)) +
  geom_hline(yintercept = 1, linetype = 2, linewidth = 0.5, colour = "grey40") +
  geom_violin(linewidth = 1.1, scale = "width", colour = "grey20") +
  geom_quasirandom(colour = "#485B7C", alpha = 0.4, size = 2, width = 0.28) +
  scale_y_continuous(breaks = seq(0, 3, 0.5)) +
  coord_cartesian(ylim = c(0.5, 2.5)) +
  labs(y = "Population-level RMSE ratio  (model / climatology null)") +
  theme(axis.title.x = element_blank(), axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 13), axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
    panel.border = element_blank())

ggsave("figures/gam_bbs_rmse_violins.pdf", p, width = 220, height = 140, units = "mm", dpi = 600)
ggsave("figures/gam_bbs_rmse_violins.png", p, width = 220, height = 140, units = "mm", dpi = 600)
cat("species plotted:", n_distinct(dat$species_id), "\n")
print(as.data.frame(dat %>% group_by(model) %>%
  summarise(median_ratio = round(median(ratio, na.rm = TRUE), 3),
    share_below_1 = round(mean(ratio < 1, na.rm = TRUE), 3), .groups = "drop")))
cat("\nsaved -> figures/gam_bbs_rmse_violins.pdf / .png\n")
