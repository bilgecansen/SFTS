# Single-row violin of species-wide correlation of per-population TEST trends
# (one point/species), four main models. Reference line at 0.
library(tidyverse)
library(ggbeeswarm)
theme_set(theme_bw())

res <- readRDS("data/gam_bbs_trend_results.rds")
model_lv <- c("Static", "Dynamic", "Decomposed", "SVC")
dat <- res %>%
  select(species_id, ends_with("_tr")) %>%
  pivot_longer(-species_id, names_to = "model", values_to = "r") %>%
  mutate(model = recode(str_remove(model, "_tr"),
    static = "Static", dynamic = "Dynamic", decomp = "Decomposed", svc = "SVC"),
    model = factor(model, levels = model_lv))

p <- ggplot(dat, aes(x = model, y = r)) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4, colour = "grey55") +
  geom_violin(linewidth = 1.2, scale = "width", colour = "grey20") +
  geom_quasirandom(colour = "#3F6B54", alpha = 0.4, size = 2, width = 0.28) +
  scale_y_continuous(breaks = seq(-1, 1, 0.25)) +
  coord_cartesian(ylim = c(-1, 1)) +
  labs(y = "Species-wide correlation of population trends") +
  theme(axis.title.x = element_blank(), axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 13), axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
    panel.border = element_blank())

ggsave("figures/gam_bbs_trend_violins.pdf", p, width = 220, height = 150, units = "mm", dpi = 600)
ggsave("figures/gam_bbs_trend_violins.png", p, width = 220, height = 150, units = "mm", dpi = 600)
cat("species plotted:", n_distinct(dat$species_id), "\n")
print(as.data.frame(dat %>% group_by(model) %>%
  summarise(median_r = round(median(r, na.rm = TRUE), 3),
    share_pos = round(mean(r > 0, na.rm = TRUE), 3), .groups = "drop")))
cat("\nsaved -> figures/gam_bbs_trend_violins.pdf / .png\n")
