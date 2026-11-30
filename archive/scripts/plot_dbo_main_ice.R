# The main RF figures with an ice-only row added.
#
# Same layout and same partitioning as plot_dbo_main.R, but the model axis is not collapsed
# to a per-cell maximum. Two named models occupy two rows:
#
#   Decomposed + Lat/Long   Depth, Latitude, Longitude and all four components of every
#                           in-situ variable. No ice. The canonical model.
#   Ice only                region identity plus the global, regional and residual
#                           components of the four ice variables. No environment, no
#                           coordinates, and no ice_*_spatial -- the structure behind the
#                           top row of dbo_ice_global_trajectory.png.
#
# Reads data/rf_ice_main_preds.rds (written by fit_rf_ice_main.R); nothing is refitted.
# Every part below is a piece of the same four-way decomposition -- station -> year ->
# region:year -> residual -- and the parts within a component recombine to it.
#
#   Abundance distribution        across regions, then within each band
#   Global and regional           the network-wide year effect, then each band's departure
#     trajectory
#   Station trajectory            what is left at one station in one year, by band
#
# The trajectory panel is omitted under LOSO, as in the canonical figure.
#
# Output: figures/dbo_main_ice_loso.{png,pdf}, figures/dbo_main_ice_traintest.{png,pdf}

suppressMessages(library(tidyverse))

MIN_RESID_DF <- 15
RUNG_LAB <- c(family = "Family (57)", class = "Class (7)", total = "Total (1)")
COLS <- c("Family (57)" = "#9ECAE1", "Class (7)" = "#4292C6", "Total (1)" = "#08519C")
MOD_LAB <- c(svc = "Decomposed + Lat/Long", ice = "Ice only")
PT <- 2.8; FLOOR <- -0.5; GUT <- -0.72; HIDE <- 99; TOP <- 1.04

p <- readRDS("data/rf_ice_main_preds.rds") %>% mutate(ry = paste(DBOreg, year))
regs <- sort(unique(p$DBOreg))

parts_of <- function(t) {
  g <- function(v) {
    f_reg <- fitted(lm(v ~ factor(t$DBOreg)))
    f_stn <- fitted(lm(v ~ factor(t$DBOreg) + factor(t$stn)))
    f1 <- fitted(lm(v ~ factor(t$stn)))
    f2 <- fitted(lm(v ~ factor(t$stn) + factor(t$year)))
    f3 <- fitted(lm(v ~ factor(t$stn) + factor(t$year) + factor(t$ry)))
    by_reg <- function(x) as.numeric(tapply(x, t$DBOreg, sum)[regs])
    c(sum((f_reg - mean(v))^2), by_reg((f_stn - f_reg)^2),
      sum((f2 - f1)^2), by_reg((f3 - f2)^2), by_reg((v - f3)^2))
  }
  key <- c("ab_across", paste0("ab_", regs), "tr_global", paste0("tr_", regs),
           paste0("st_", regs))
  tibble(part = key, e = g(t$y - t$p), o = g(t$y)) %>% replace_na(list(e = 0, o = 0))
}

acc <- p %>% group_split(rung, holdout, model) %>% map_dfr(function(x) {
  r <- x %>% group_split(taxon) %>% map_dfr(function(t) {
    if (nrow(t) - (n_distinct(t$stn) + n_distinct(t$ry)) < MIN_RESID_DF) return(NULL)
    parts_of(t) })
  if (!nrow(r)) return(NULL)
  r %>% group_by(part) %>% summarise(SS_obs = sum(o), SSE = sum(e), .groups = "drop") %>%
    mutate(rung = x$rung[1], holdout = x$holdout[1], model = x$model[1],
           skill = 1 - SSE / SS_obs)
})

LAB <- c(ab_across = "Across\nregions", ab_1 = "DBO 1", ab_2 = "DBO 2", ab_3 = "DBO 3",
         tr_global = "Global", tr_1 = "DBO 1", tr_2 = "DBO 2", tr_3 = "DBO 3",
         st_1 = "DBO 1", st_2 = "DBO 2", st_3 = "DBO 3")
XLEV <- c("Across\nregions", "Global", "DBO 1", "DBO 2", "DBO 3")
PANEL <- list(
  ab = list(lev = c("ab_across","ab_1","ab_2","ab_3"), title = "Abundance distribution"),
  tr = list(lev = c("tr_global","tr_1","tr_2","tr_3"),
            title = "Global and regional trajectory"),
  st = list(lev = c("st_1","st_2","st_3"), title = "Station trajectory"))

dodge <- position_dodge(width = 0.68, preserve = "single")

make_fig <- function(hold, keys, stem, width) {
  lev <- unlist(map(PANEL[keys], "lev"))
  ttl <- map_chr(PANEL[keys], "title")
  d <- acc %>% filter(holdout == hold, part %in% lev) %>%
    mutate(panel = factor(ttl[str_sub(part, 1, 2)], ttl),
           x = factor(LAB[part], XLEV),
           rung = factor(RUNG_LAB[rung], RUNG_LAB),
           model = factor(MOD_LAB[model], MOD_LAB),
           off = skill < FLOOR,
           y_pt = ifelse(off, HIDE, skill), y_tri = ifelse(off, FLOOR, HIDE),
           y_lab = ifelse(off, FLOOR - 0.055, HIDE),
           lab = ifelse(off, sprintf("%.2f", skill), ""))
  stopifnot(!any(is.na(d$panel)), !any(is.na(d$x)), !any(is.na(d$model)))

  g <- ggplot(d, aes(x, skill, colour = rung, group = rung)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = GUT, ymax = FLOOR,
             fill = "grey94", colour = NA) +
    geom_hline(yintercept = FLOOR, colour = "grey70", linewidth = 0.3, linetype = "13") +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
    geom_linerange(aes(ymin = 0, ymax = pmax(skill, FLOOR)), position = dodge,
                   linewidth = 0.55) +
    geom_point(aes(y = y_pt), size = PT, position = dodge) +
    geom_point(aes(y = y_tri), shape = 17, size = 1.5, position = dodge,
               show.legend = FALSE) +
    geom_text(aes(y = y_lab, label = lab), position = dodge, angle = 90, hjust = 1,
              size = 1.95, show.legend = FALSE) +
    facet_grid(model ~ panel, scales = "free_x", space = "free_x") +
    scale_colour_manual(values = COLS, name = "Response") +
    scale_y_continuous(breaks = c(-0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8, 1.0),
                       labels = function(z) sprintf("%.1f", z)) +
    coord_cartesian(ylim = c(GUT, TOP)) +
    guides(colour = guide_legend(override.aes = list(size = 3))) +
    labs(x = NULL, y = "Skill  (1 - SSE / SS)", title = hold) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          strip.background = element_rect(fill = "grey95", colour = "grey80"),
          plot.title = element_text(size = 11),
          axis.text.x = element_text(size = 7.5, lineheight = 0.9),
          legend.position = "bottom")

  ggsave(sprintf("figures/%s.png", stem), g, width = width, height = 165,
         units = "mm", dpi = 300)
  ggsave(sprintf("figures/%s.pdf", stem), g, width = width, height = 165, units = "mm")
  cat(sprintf("saved -> figures/%s.png\n", stem))
}

make_fig("LOSO",       c("ab", "st"),       "dbo_main_ice_loso",      140)
make_fig("Train/test", c("ab", "tr", "st"), "dbo_main_ice_traintest", 190)

cat("\n")
print(as.data.frame(acc %>%
  mutate(model = MOD_LAB[model]) %>%
  transmute(holdout, model, rung, part, skill = round(skill, 3)) %>%
  pivot_wider(names_from = part, values_from = skill) %>%
  arrange(holdout, model, rung)), row.names = FALSE)
