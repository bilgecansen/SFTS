# Spatial-redundancy figure: the random-forest and GDM arms on one axis.
#
# Reads data/rf_dbo_redundancy.rds (scripts/fit_rf_dbo_redundancy.R) and
# data/gdm_dbo_redundancy.rds (scripts/fit_gdm_dbo_redundancy.R).
#
# Four series, all scored as skill = 1 - SSE / SS_obs against a no-variation null on their
# own response, so 0 means the same thing for each:
#   Abundance distribution / Global trajectory / Regional trajectory
#       -- RF on fourth-root family biomass, decomposed + Lat/Long
#   Community turnover
#       -- GDM spatial turnover, WITHIN-REGION pairs only. The pooled and cross-region
#          numbers are dropped: cross-region skill sits at zero throughout and is coarse
#          band discrimination rather than fine-grained turnover, and pooling the two
#          masks both (their curves move in opposite directions and cancel). Those numbers
#          remain in data/gdm_dbo_redundancy.rds.
#
# x axis: stations removed together, k = 1, 2, 3 and then a whole region.
#
# The PANEL shows the contiguous design only -- the k removed stations are neighbours,
# taken as a sliding window by latitude within a region. The TABLE beside it carries both
# designs, the random one being k drawn from the same region without regard to adjacency
# (every subset enumerated). Random exists as a separate thing only at k = 2 and k = 3: at
# k = 1 and at the region rung there is one way to choose, marked "-" in the table.
#
# Output: figures/dbo_redundancy.{png,pdf}

suppressMessages(library(tidyverse))

RUNGS <- c("1", "2", "3", "region")
SER <- c("Abundance distribution", "Global trajectory", "Regional trajectory",
         "Community turnover")
COLS <- c("Abundance distribution" = "#DD9100", "Global trajectory"   = "#1B7837",
          "Regional trajectory"    = "#762A83", "Community turnover"  = "#254F9A")
XLAB <- c(`1` = "1\n(15 left)", `2` = "2\n(14 left)", `3` = "3\n(13 left)",
          region = "whole region\n(9-12 left)")

rf <- readRDS("data/rf_dbo_redundancy.rds") %>%
  filter(component %in% c("abundance", "global", "regional")) %>%
  transmute(series = recode(component,
              abundance = "Abundance distribution", global = "Global trajectory",
              regional  = "Regional trajectory"),
            rung, design, skill)

gd <- readRDS("data/gdm_dbo_redundancy.rds") %>%
  filter(kind == "Within region") %>%
  transmute(series = "Community turnover", rung, design, skill)

d_all <- bind_rows(rf, gd) %>%
  mutate(series = factor(series, SER), rung = factor(rung, RUNGS),
         design = factor(design, c("contiguous", "random")))
stopifnot(!any(is.na(d_all$series)), !any(is.na(d_all$rung)), nrow(d_all) == 32)

# Only the CONTIGUOUS design is drawn. The random arm exists as a separate thing at k = 2
# and k = 3 only -- at k = 1 and at the region rung there is one way to choose the
# held-out set -- so it made a two-point stub that cluttered the panel without carrying
# the shape of the gradient. It is kept in the table instead. The design still appears in
# the legend, as one key, so the panel says what it is showing.
d <- filter(d_all, design == "contiguous") %>% mutate(design = droplevels(design))

ALPHA <- 0.7

g <- ggplot(d, aes(rung, skill, colour = series, group = interaction(series, design))) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_line(aes(linetype = design), linewidth = 1.1, alpha = ALPHA) +
  geom_point(aes(shape = design), size = 2.8, fill = "white", stroke = 0.7,
             alpha = ALPHA) +
  scale_colour_manual(values = COLS, name = NULL) +
  # "dashed" rather than a custom pattern: a short custom pattern renders as a stray
  # detached segment beside the point glyph in the legend key
  scale_linetype_manual(values = c(contiguous = "solid", random = "dashed"), name = NULL) +
  scale_shape_manual(values = c(contiguous = 16, random = 21), name = NULL) +
  scale_x_discrete(labels = XLAB) +
  scale_y_continuous(breaks = seq(-1, 0.8, 0.2), labels = function(x) sprintf("%.1f", x)) +
  # Keys drawn at full opacity so they stay legible while the panel is translucent.
  # linetype and shape merge into one legend, so override.aes goes on linetype only --
  # setting it on both raises "Duplicated `override.aes` is ignored".
  guides(colour = guide_legend(order = 2, nrow = 1,
                               override.aes = list(alpha = 1, size = 2.2)),
         linetype = guide_legend(order = 1, nrow = 1,
                                 override.aes = list(alpha = 1, size = 2.2)),
         shape = guide_legend(order = 1, nrow = 1)) +
  labs(x = "Stations removed together", y = "Skill  (1 - SSE / SS)",
       title = "Spatial redundancy of the DBO network") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        plot.title = element_text(size = 11),
        legend.position = "bottom", legend.box = "horizontal",
        legend.key.width = unit(24, "pt"), legend.text = element_text(size = 8.5),
        legend.spacing.x = unit(6, "pt"), legend.margin = margin(t = 0, b = 0))

# ---- the same numbers as a table beside the panel ----------------------------------------
# gridExtra::tableGrob renders the table, patchwork::wrap_elements drops it into the
# layout. A hyphen marks the two rungs where the random design does not exist separately;
# an en dash would be nicer but the pdf device cannot encode it and substitutes a hyphen
# with a warning anyway.
tab_src <- d_all %>%
  mutate(val = ifelse(design == "random" & rung %in% c("1", "region"), NA, skill)) %>%
  select(series, design, rung, val) %>%
  pivot_wider(names_from = rung, values_from = val) %>%
  arrange(series, design)

tab <- tab_src %>%
  transmute(Series = ifelse(design == "contiguous", as.character(series), ""),
            Design = as.character(design),
            across(all_of(RUNGS), ~ ifelse(is.na(.x), "-", sprintf("%.3f", .x)))) %>%
  rename(`k = 1` = `1`, `k = 2` = `2`, `k = 3` = `3`, `region` = `region`) %>%
  as.data.frame()

nr <- nrow(tab); nc <- ncol(tab)
# fg_params vectors run COLUMN-major over the core cells
core_col <- c(unname(COLS[as.character(tab_src$series)]), rep("grey25", nr * (nc - 1)))
th <- gridExtra::ttheme_minimal(
  base_size = 7.2,
  core = list(fg_params = list(col = core_col, fontface = c(rep(2, nr), rep(1, nr * 4)),
                               hjust = c(rep(0, nr * 2), rep(1, nr * 4)),
                               x = c(rep(0.02, nr * 2), rep(0.94, nr * 4))),
              bg_params = list(fill = c("white", "grey96"), col = NA)),
  colhead = list(fg_params = list(col = "grey20", fontface = 2,
                                  hjust = c(0, 0, rep(1, 4)),
                                  x = c(0.02, 0.02, rep(0.94, 4)))))
tg <- gridExtra::tableGrob(tab, rows = NULL, theme = th)

# guides = "collect" moves the legend to the foot of the WHOLE assembly, so it can spread
# across the full canvas rather than being squeezed under the panel alone
g2 <- g + patchwork::wrap_elements(full = tg) +
  patchwork::plot_layout(widths = c(1.55, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal")

ggsave("figures/dbo_redundancy.png", g2, width = 250, height = 118, units = "mm", dpi = 300)
ggsave("figures/dbo_redundancy.pdf", g2, width = 250, height = 118, units = "mm")
cat("saved -> figures/dbo_redundancy.png\n\n")

print(tab, row.names = FALSE)
