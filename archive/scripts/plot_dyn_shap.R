# ARCHIVED 2026-11-30: SHAP was removed from the analysis. This was paper fig5 (SHAP attribution
# of prediction skill); its code matched the fig5 section of scripts/plot_figures.R at a3f09f3.
# Outputs now go to archive/.
#
# SHAP attribution of the global and regional trajectory skill, dynamic model, total biomass.
#
# An exact alternative to permutation importance (that version is in archive/scripts/,
# superseded because its leading effects had standard deviations as large as the effects).
# TreeSHAP splits
# every prediction into a baseline plus one contribution per variable,
#
#     p_i = phi_0 + sum_j  phi_ij
#
# and the four-way decomposition is a set of linear projections. Both operations are linear
# and every projection reproduces a constant, so the constant baseline drops out and the
# trajectory of the PREDICTION decomposes exactly into a sum over variables:
#
#     g(p) = sum_j g(phi_j)          g = the global (or a band's regional) projection
#
# That gives an exact per-variable split of the trajectory SKILL. With
# SS = ||g(y)||^2 and SSE = ||g(y) - g(p)||^2,
#
#     skill = 1 - SSE/SS = sum_j [ 2<g(y), g(phi_j)> - <g(phi_j), g(p)> ] / SS
#
# so each variable's contribution is that bracket over SS, POSITIVE if the variable's
# contribution moves the trajectory toward the observations and NEGATIVE if it moves it away.
# The contributions sum to the trajectory skill, asserted below. No permutation, no error
# bars, no Monte Carlo noise -- unlike the permutation version, where the leading effects
# had standard deviations as large as the effects themselves.
#
# FOUR PANELS matching plot_dyn_trajectory.R: the network-wide global trajectory, then each
# band's regional trajectory scored on its own rows.
#
# What this does NOT do: SHAP attributes what the model USES. A variable can be given a
# large contribution and still be scored negatively here, which is the informative case --
# the model leans on it and is worse off for it out of sample.
#
# Predictors are strongly correlated (salinity with the nutrients, the sediment variables
# with each other), and SHAP divides credit among correlated variables in ways the data do
# not uniquely determine. Treat the ordering as indicative.
#
# PHOSPHATE IS EXCLUDED, as everywhere in the workflow: its test values reach 11.6
# training standard deviations beyond the training maximum, GDM shrank its I-spline to
# exactly zero, and it carried the largest negative SHAP contribution to the global
# trajectory.
#
# LATITUDE AND LONGITUDE ARE PREDICTORS, as in every forest in the workflow. They are
# station-constant, so they cannot contribute to a year effect directly; what they can do is
# carry station identity so the environmental variables no longer have to, and the panels
# below score whether that trade pays off trajectory by trajectory.
#
# Output: archive/figures/dyn_shap.{png,pdf}, archive/data/dyn_shap.rds

suppressMessages({ library(tidyverse); library(ranger); library(treeshap) })

set.seed(1)
NTREE <- 2000
base <- c("Temp","Salinity","integchla","sedchla","Ammonia",
          "NiTriTra","Silicate","phigte5","TOC","cn")
TERMS <- c("Depth", base, "Latitude", "Longitude")
NICE <- c(Depth = "Depth", Latitude = "Latitude", Longitude = "Longitude",
          Temp = "Bottom temperature", Salinity = "Bottom salinity",
          integchla = "Integrated chl a", sedchla = "Sediment chl a",
          Ammonia = "Ammonia", NiTriTra = "Nitrite + nitrate",
          Silicate = "Silicate", phigte5 = "Silt and clay (>=5 phi)",
          TOC = "Sediment TOC", cn = "Sediment C:N")

env <- readRDS("data/decomp_dbo_traintest.rds") %>% select(-DBOreg)
tot <- readRDS("data/dbo_resp_total.rds")
d <- inner_join(tot, env, by = c("StationNme", "DataYear")) %>%
  transmute(stn = StationNme, reg = as.integer(as.character(DBOreg)), year = DataYear, set,
            y = biomass^0.25, across(all_of(TERMS))) %>%
  mutate(ry = paste(reg, year))
stopifnot(nrow(d) == nrow(tot), !anyNA(d))

tr <- filter(d, set == "train"); te <- filter(d, set == "test")
m <- ranger(as.formula(paste("y ~", paste(TERMS, collapse = " + "))), data = tr,
            num.trees = NTREE, seed = 1, num.threads = 0)
p  <- as.numeric(predict(m, data = as.data.frame(te[TERMS]))$predictions)

sh <- treeshap(ranger.unify(m, as.data.frame(tr[TERMS])),
               as.data.frame(te[TERMS]), verbose = FALSE)$shaps
sh <- as.matrix(sh)[, TERMS, drop = FALSE]
stopifnot(max(abs(p - (mean(p) - mean(rowSums(sh)) + rowSums(sh)))) < 1e-8)

# ---- projections --------------------------------------------------------------------------
S <- factor(te$stn); Y <- factor(te$year); R <- factor(te$ry)
H <- function(f) { M <- model.matrix(f); M %*% MASS::ginv(M) }
H1 <- H(~ S); H2 <- H(~ S + Y); H3 <- H(~ S + Y + R)
g_global   <- function(v) as.numeric((H2 - H1) %*% v)
g_regional <- function(v) as.numeric((H3 - H2) %*% v)

regs <- sort(unique(te$reg))
PANELS <- c("Global", paste("DBO", regs))

# contribution of each variable to a trajectory's skill, on a given set of rows
attribute <- function(gfun, keep) {
  gy <- gfun(te$y)[keep]; gp <- gfun(p)[keep]
  SS <- sum(gy^2); SSE <- sum((gy - gp)^2)
  gj <- map(TERMS, ~ gfun(sh[, .x])[keep])
  contrib <- map_dbl(gj, ~ (2 * sum(gy * .x) - sum(.x * gp)) / SS)
  stopifnot(abs(sum(contrib) - (1 - SSE / SS)) < 1e-8,          # contributions sum to skill
            max(abs(gp - reduce(gj, `+`))) < 1e-8)              # g(p) = sum_j g(phi_j)
  list(skill = 1 - SSE / SS, contrib = set_names(contrib, TERMS))
}

res <- c(list(Global = attribute(g_global, rep(TRUE, nrow(te)))),
         set_names(map(regs, ~ attribute(g_regional, te$reg == .x)), paste("DBO", regs)))

sk  <- map_dbl(res, "skill")
imp <- imap_dfr(res, ~ tibble(panel = .y, var = TERMS, contrib = .x$contrib))
saveRDS(list(contrib = imp, skill = sk), "archive/data/dyn_shap.rds")

cat("skill by panel (the contributions sum to these):\n")
print(round(sk, 3))

# ---- figure ---------------------------------------------------------------------------------
# Out-of-sample skill on later years with their observed covariates (a hindcast, not a
# forecast); the wording lives here so it can be changed in one place.
SKILL_LAB <- "Prediction skill"
# Goldfinch palette: positive contributions gold, negative the palette's brown
POS <- "#E09A42"; NEG <- "#977F5C"
# where each panel's skill is shown: "title" puts it in parentheses in the panel title, "box"
# in a two-row boxed label placed in the panel's largest empty area
SKILL_AT <- "title"

ord <- imp %>% group_by(var) %>% summarise(o = mean(contrib), .groups = "drop") %>% arrange(o)
NV  <- length(TERMS)
pd <- imp %>% mutate(var = factor(NICE[var], NICE[ord$var]),
                     panel = factor(panel, PANELS),
                     sign = contrib > 0,
                     yi = as.integer(var))          # row position on the discrete axis

W <- 180; H <- 150                                  # figure size, mm
LSIZE <- 3.4; LPAD <- 2.5                           # label text size (mm) and padding (pt)
BAR_W <- 0.62; YEXP <- 0.6                          # bar width; y expansion, in rows

STRIP <- setNames(if (SKILL_AT == "title")
                    sprintf("%s (%s %+.3f)", PANELS, tolower(SKILL_LAB), sk[PANELS])
                  else PANELS, PANELS)

g0 <- ggplot(pd, aes(contrib, var, fill = sign)) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.45) +
  geom_col(width = BAR_W) +
  facet_wrap(~ panel, nrow = 2, scales = "free_x", labeller = as_labeller(STRIP)) +
  scale_y_discrete(expand = expansion(add = YEXP)) +
  scale_fill_manual(values = c(`TRUE` = POS, `FALSE` = NEG), guide = "none") +
  labs(x = paste("Contribution to", tolower(SKILL_LAB)), y = NULL,
       title = "Dynamic model, total biomass, train/test: SHAP attribution") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(linewidth = 0.25),
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        plot.title = element_text(size = 10))

# ---- skill box placement ------------------------------------------------------------------
# Two rows, the skill on the second. Each panel's box goes to the centre of its largest empty
# area: a grid of candidate centres is scored by the distance (mm) from the box to the nearest
# bar, the zero line or the panel edge, and the best-scoring centre wins. Box and panel sizes
# are measured from the real text metrics and the real layout, not guessed.
g <- g0
if (SKILL_AT == "box") {
lab <- tibble(panel = factor(names(sk), PANELS),
              t = sprintf("%s\n%+.3f", SKILL_LAB, sk))

measure <- function(expr) {
  grDevices::pdf(NULL, width = W / 25.4, height = H / 25.4); on.exit(grDevices::dev.off())
  expr
}
panel_mm <- measure({
  gt <- ggplotGrob(g0)
  nw <- grid::unitType(gt$widths) == "null"; nh <- grid::unitType(gt$heights) == "null"
  fw <- sum(grid::convertWidth(gt$widths[!nw], "mm", valueOnly = TRUE))
  fh <- sum(grid::convertHeight(gt$heights[!nh], "mm", valueOnly = TRUE))
  c(w = (W - fw) / sum(as.numeric(gt$widths[nw])),
    h = (H - fh) / sum(as.numeric(gt$heights[nh])))
})
box_mm <- measure({
  tg <- grid::textGrob(lab$t[1], gp = grid::gpar(fontsize = LSIZE * .pt, lineheight = 1.2))
  pad <- 2 * LPAD * 25.4 / 72
  c(w = max(map_dbl(lab$t, ~ grid::convertWidth(grid::grobWidth(
          grid::textGrob(.x, gp = grid::gpar(fontsize = LSIZE * .pt, lineheight = 1.2))),
          "mm", valueOnly = TRUE))) + pad,
    h = grid::convertHeight(grid::grobHeight(tg), "mm", valueOnly = TRUE) + pad)
})

place <- function(dp) {
  lo <- min(dp$contrib, 0); hi <- max(dp$contrib, 0)
  xl <- lo - 0.05 * (hi - lo); xh <- hi + 0.05 * (hi - lo)      # ggplot's default expansion
  yl <- 1 - YEXP; yh <- NV + YEXP
  mx <- function(x) (x - xl) / (xh - xl) * panel_mm[["w"]]     # data -> mm within the panel
  my <- function(y) (y - yl) / (yh - yl) * panel_mm[["h"]]
  ob <- tibble(x0 = mx(pmin(0, dp$contrib)), x1 = mx(pmax(0, dp$contrib)),
               y0 = my(dp$yi - BAR_W / 2), y1 = my(dp$yi + BAR_W / 2)) %>%
    add_row(x0 = mx(0), x1 = mx(0), y0 = 0, y1 = panel_mm[["h"]])
  bw <- box_mm[["w"]]; bh <- box_mm[["h"]]
  cand <- expand_grid(cx = seq(bw / 2, panel_mm[["w"]] - bw / 2, length.out = 60),
                      cy = seq(bh / 2, panel_mm[["h"]] - bh / 2, length.out = 60))
  score <- map2_dbl(cand$cx, cand$cy, function(cx, cy) {
    b <- c(cx - bw / 2, cx + bw / 2, cy - bh / 2, cy + bh / 2)
    dx <- pmax(ob$x0 - b[2], b[1] - ob$x1, 0); dy <- pmax(ob$y0 - b[4], b[3] - ob$y1, 0)
    min(sqrt(dx^2 + dy^2), b[1], panel_mm[["w"]] - b[2], b[3], panel_mm[["h"]] - b[4])
  })
  best <- cand[which.max(score), ]
  tibble(x = xl + best$cx / panel_mm[["w"]] * (xh - xl),
         y = yl + best$cy / panel_mm[["h"]] * (yh - yl), clear_mm = max(score))
}
lab <- lab %>% mutate(pos = map(panel, ~ place(filter(pd, panel == .x)))) %>% unnest(pos)
stopifnot(all(lab$clear_mm > 0))                    # no box touches a bar or the zero line

g <- g0 +
  geom_label(data = lab, aes(x = x, y = y, label = t), inherit.aes = FALSE,
             size = LSIZE, lineheight = 1.2, colour = "black", fill = "white",
             linewidth = 0.3, label.r = unit(0, "pt"), label.padding = unit(LPAD, "pt"))
cat(sprintf("\nskill box %.1f x %.1f mm; clearance %s mm\n", box_mm[["w"]], box_mm[["h"]],
            paste(sprintf("%.1f", lab$clear_mm), collapse = " / ")))
}

ggsave("archive/figures/dyn_shap.png", g, width = W, height = H, units = "mm", dpi = 300)
ggsave("archive/figures/dyn_shap.pdf", g, width = W, height = H, units = "mm")
cat("\nsaved -> archive/figures/dyn_shap.png\n\n")

print(as.data.frame(imp %>% mutate(variable = NICE[var]) %>%
  arrange(factor(panel, PANELS), desc(contrib)) %>%
  transmute(panel, variable, contribution = round(contrib, 3))), row.names = FALSE)
