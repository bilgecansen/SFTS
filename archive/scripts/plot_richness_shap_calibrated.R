# ARCHIVED 2026-11-30: SHAP and the post-hoc calibration were removed from the analysis.
# This was paper fig7 (family richness: SHAP attribution and calibrated dynamic GAM
# predictions), the fig7 section of scripts/plot_figures.R at commit a3f09f3. The current
# richness figure uses the full dynamic GAM and no SHAP panel.
# Output now goes to archive/figures/richness_gam_shap_calibrated.{png,pdf}.
#
#
# Three panels for the network-wide (global) trajectory of family richness:
#
#   a  per-variable attribution of the global-trajectory skill of the FULL dynamic GAM
#      (gam_dynamic in scripts/fit_ladder.R, the best richness model on that component)
#   b  global trajectory, observed vs the CALIBRATED dynamic GAM
#   c  network mean richness, observed vs the same calibrated GAM
#
# Panel a's skill belongs to the full model, b and c's to the calibrated one, so panel a's
# strip names its model.
#
# SHAP FOR AN ADDITIVE MODEL IS EXACT AND CLOSED-FORM. The GAM's prediction is
#
#     p_i = b0 + sum_j f_j(x_ij)
#
# and mgcv centres every smooth so it averages zero over the training data, so each term value
# f_j(x_ij) is the interventional SHAP value of variable j against a training-data background.
# The 2-D smooth s(Latitude, Longitude) is one term, reported as "Position". From there the
# attribution is fig5's: the global projection g is linear and reproduces constants, so
# g(p) = sum_j g(f_j), and with SS = ||g(y)||^2,
#
#     skill = 1 - SSE/SS = sum_j [ 2<g(y), g(f_j)> - <g(f_j), g(p)> ] / SS
#
# The contributions sum to the global-trajectory skill, asserted against data/ladder_skill.rds.
# Terms that select = TRUE shrinks to zero (edf < 0.01) contribute exactly nothing and are
# left off panel a.
#
# CALIBRATION. The GAM is refitted on the variables whose contribution in panel a is POSITIVE
# -- sediment C:N and sediment TOC on the canonical data. Those contributions are scored on the
# test block, so THE SELECTION USED THE TEST RESPONSE AND IS POST-HOC, as fig6's reduced set is
# for total biomass, and must be reported as such.
#
# Panels b and c follow fig6:
#   2001-2012   LEAVE-ONE-OUT predictions over the 115 training station-years (a GAM has no
#               out-of-bag predictions; each row is predicted by a GAM fitted to the other 114)
#   2013-2019   ordinary predictions for the held-out block
#   the global component is computed WITHIN each block, so each half is centred on its own
#   means; the dashed rule marks the boundary
#   titles carry prediction skill, 1 - SSE/SS_obs on the plotted series over 2013-2019
#
# Model settings exactly as gam_fit() in fit_ladder.R: k = 5 smooths, s(Latitude, Longitude,
# k = 12) when position is in the set, select = TRUE, test covariates clamped to the training
# range, predictions truncated at zero. Phosphate is dropped. Richness is untransformed.
#
# Output: archive/figures/richness_gam_shap_calibrated.{png,pdf}

suppressMessages({ library(tidyverse); library(patchwork); library(mgcv) })

K <- 5; KS <- 12; EDF_MIN <- 0.01
DROP <- "Phosphate"; BU <- "breakup"

# ---- data, built as fit_ladder.R builds it --------------------------------------------------
ice <- readRDS("data/data_sic_vars.rds") %>% select(StationNme, DataYear, all_of(BU)) %>%
  group_by(StationNme) %>%
  mutate(breakup = ifelse(is.na(breakup), median(breakup, na.rm = TRUE), breakup)) %>%
  ungroup()
env <- readRDS("data/decomp_dbo_traintest.rds") %>%
  select(-starts_with(paste0(DROP, "_")), -all_of(DROP)) %>%
  inner_join(ice, by = c("StationNme", "DataYear"))
env <- bind_rows(filter(env, set == "train"), filter(env, set == "test"))
v <- setdiff(sub("_spatial$", "", grep("_spatial$", names(env), value = TRUE)), BU)
TERMS <- c("Depth", v)

d <- readRDS("data/dbo_resp_richness.rds") %>%
  inner_join(select(env, -DBOreg), by = c("StationNme", "DataYear")) %>%
  mutate(resp = richness)
tr <- filter(d, set == "train"); te <- filter(d, set == "test")

clamp <- function(nd, terms) {
  for (k in terms) nd[[k]] <- pmin(pmax(nd[[k]], min(tr[[k]])), max(tr[[k]]))
  nd
}
gam_model <- function(terms, dat, spatial) {
  rhs <- c(sprintf("s(%s, k=%d)", terms, K),
           if (spatial) sprintf("s(Latitude, Longitude, k=%d)", KS))
  bam(as.formula(paste("resp ~", paste(rhs, collapse = " + "))), data = dat,
      method = "fREML", discrete = TRUE, select = TRUE)
}
gam_pred <- function(terms, dat, nd, spatial) {
  m <- gam_model(terms, dat, spatial)
  for (k in terms) nd[[k]] <- pmin(pmax(nd[[k]], min(dat[[k]])), max(dat[[k]]))
  pmax(as.numeric(predict(m, newdata = nd)), 0)
}

# ---- panel a: the full model and its exact SHAP attribution ---------------------------------
m  <- gam_model(TERMS, tr, spatial = TRUE)
nd <- clamp(te, TERMS)
p_link <- as.numeric(predict(m, newdata = nd)); p <- pmax(p_link, 0)
stopifnot(all(p_link > 0))                           # the zero truncation never binds
ref <- readRDS("data/ladder_preds.rds") %>% filter(rung == "richness", model == "gam_dynamic")
cmp <- inner_join(tibble(stn = te$StationNme, year = te$DataYear, p = p), ref,
                  by = c("stn", "year"), suffix = c("", "_ref"))
stopifnot(nrow(cmp) == nrow(ref), max(abs(cmp$p - cmp$p_ref)) < 1e-8)

tm <- predict(m, newdata = nd, type = "terms")
stopifnot(max(abs(p - (coef(m)[["(Intercept)"]] + rowSums(tm)))) < 1e-8)
colnames(tm) <- sub("^s\\((.*)\\)$", "\\1", colnames(tm))
colnames(tm)[colnames(tm) == "Latitude,Longitude"] <- "Position"
VARS <- colnames(tm)

S <- factor(te$StationNme); Y <- factor(te$DataYear)
H <- function(f) { M <- model.matrix(f); M %*% MASS::ginv(M) }
G <- H(~ S + Y) - H(~ S)
g <- function(x) as.numeric(G %*% x)
gy <- g(te$resp); gp <- g(p); SS <- sum(gy^2)
gj <- map(VARS, ~ g(tm[, .x]))
contrib <- set_names(map_dbl(gj, ~ (2 * sum(gy * .x) - sum(.x * gp)) / SS), VARS)
sk_full <- 1 - sum((gy - gp)^2) / SS
sk_ref <- readRDS("data/ladder_skill.rds") %>%
  filter(rung == "richness", model == "gam_dynamic", component == "global") %>% pull(skill)
stopifnot(abs(sum(contrib) - sk_full) < 1e-8, max(abs(gp - reduce(gj, `+`))) < 1e-8,
          abs(sk_full - sk_ref) < 0.005)

edf <- summary(m)$s.table[, "edf"]
names(edf) <- sub("^s\\((.*)\\)$", "\\1", names(edf))
names(edf)[names(edf) == "Latitude,Longitude"] <- "Position"
imp <- tibble(var = VARS, contrib = contrib, edf = as.numeric(edf[VARS])) %>%
  mutate(effect = edf >= EDF_MIN)
stopifnot(!anyNA(imp$edf), all(abs(imp$contrib[!imp$effect]) < 1e-3))

# ---- the calibrated model: positive contributions only --------------------------------------
# `effect` keeps out the shrunk-to-zero terms, whose contributions are floating-point noise
# that can land either side of zero
KEEP <- imp %>% filter(effect, contrib > 0) %>% pull(var)
SP_C <- "Position" %in% KEEP
TC <- setdiff(KEEP, "Position")
cat(sprintf("calibrated set: %s%s\n", paste(TC, collapse = ", "),
            if (SP_C) " + s(Latitude, Longitude)" else ""))

p_te  <- gam_pred(TC, tr, te, SP_C)
p_loo <- map_dbl(seq_len(nrow(tr)), function(i)
  gam_pred(TC, tr[-i, ], tr[i, , drop = FALSE], SP_C))
pc <- bind_rows(
  tibble(stn = tr$StationNme, year = tr$DataYear, set = "train", y = tr$resp, p = p_loo),
  tibble(stn = te$StationNme, year = te$DataYear, set = "test",  y = te$resp, p = p_te))
BOUND <- (max(tr$DataYear) + min(te$DataYear)) / 2

glob <- function(x, stn, yr) as.numeric(fitted(lm(x ~ factor(stn) + factor(yr))) -
                                         fitted(lm(x ~ factor(stn))))
ser <- pc %>% group_split(set) %>% map_dfr(function(b)
  tibble(year = b$year, set = b$set, og = glob(b$y, b$stn, b$year),
         pg = glob(b$p, b$stn, b$year))) %>%
  group_by(year, set) %>% summarise(Observed = mean(og), Predicted = mean(pg), .groups = "drop")
raw <- pc %>% group_by(year, set) %>%
  summarise(Observed = mean(y), Predicted = mean(p), .groups = "drop")
pred_skill <- function(s) {
  t <- filter(s, set == "test")
  1 - sum((t$Observed - t$Predicted)^2) / sum((t$Observed - mean(t$Observed))^2)
}

# ---- figure ---------------------------------------------------------------------------------
NICE <- c(Depth = "Depth", Position = "Position (Lat/Long smooth)",
          Temp = "Bottom temperature", Salinity = "Bottom salinity",
          integchla = "Integrated chl a", sedchla = "Sediment chl a",
          Ammonia = "Ammonia", NiTriTra = "Nitrite + nitrate",
          Silicate = "Silicate", phigte5 = "Silt and clay (>=5 phi)",
          TOC = "Sediment TOC", cn = "Sediment C:N")
stopifnot(all(VARS %in% names(NICE)))
POS <- "#E09A42"; NEG <- "#977F5C"          # as fig5
OBS <- "#68481F"; PRD <- "#E09A42"          # as fig6
YR <- range(d$DataYear)

theme_r <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        plot.tag = element_text(face = "bold", size = 11))

ga <- imp %>% filter(effect) %>% arrange(contrib) %>%
  mutate(var = factor(NICE[var], NICE[var]), sign = contrib > 0,
         panel = sprintf("Global, full model (prediction skill %+.2f)", sk_full)) %>%
  ggplot(aes(contrib, var, fill = sign)) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.45) +
  geom_col(width = 0.62) +
  facet_wrap(~ panel) +
  scale_y_discrete(expand = expansion(add = 0.6)) +
  scale_fill_manual(values = c(`TRUE` = POS, `FALSE` = NEG), guide = "none") +
  labs(x = "Contribution to prediction skill", y = NULL) +
  theme_r + theme(panel.grid.major.y = element_line(linewidth = 0.25))

series_panel <- function(s, ylab) {
  s %>% complete(year = YR[1]:YR[2]) %>%
    pivot_longer(c(Observed, Predicted), names_to = "series", values_to = "val") %>%
    mutate(panel = sprintf("Global (prediction skill %+.2f)", pred_skill(s))) %>%
    ggplot(aes(year, val, colour = series)) +
    geom_vline(xintercept = BOUND, linetype = "22", colour = "grey45", linewidth = 0.4) +
    geom_line(linewidth = 0.8, na.rm = TRUE) + geom_point(size = 1.7, na.rm = TRUE) +
    facet_wrap(~ panel) +
    scale_colour_manual(values = c(Observed = OBS, Predicted = PRD), name = NULL) +
    scale_x_continuous(breaks = seq(2002, 2018, 4), limits = YR) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.08))) +
    labs(x = NULL, y = ylab) +
    theme_r
}

# six-column grid: panel a spans the left four (2/3 of the width), b and c three each;
# free() keeps panel a's long variable labels from shifting panel b's axis
fig <- free(ga) + series_panel(ser, "Trajectory") +
  series_panel(raw, "Mean family richness") +
  plot_layout(design = "AAAA##\nBBBCCC", heights = c(0.8, 1), guides = "collect") +
  plot_annotation(title = "Calibrated dynamic GAM predictions", tag_levels = "a",
                  theme = theme(plot.title = element_text(size = 11))) &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

ggsave("archive/figures/richness_gam_shap_calibrated.png", fig, width = 180, height = 150, units = "mm", dpi = 300)
ggsave("archive/figures/richness_gam_shap_calibrated.pdf", fig, width = 180, height = 150, units = "mm")
cat("saved -> archive/figures/richness_gam_shap_calibrated.png\n\n")

cat("panel a, full gam_dynamic: contribution to global-trajectory skill\n")
print(as.data.frame(imp %>% arrange(desc(contrib)) %>%
  transmute(variable = NICE[var], contribution = round(contrib, 3), edf = round(edf, 2),
            plotted = effect, calibrated = var %in% KEEP)), row.names = FALSE)
stats <- function(s, lab) s %>% group_by(set) %>%
  summarise(r = cor(Observed, Predicted), RMSE = sqrt(mean((Observed - Predicted)^2)),
            .groups = "drop") %>%
  transmute(series = lab, block = ifelse(set == "train", "fit (LOO)", "forecast"),
            r = round(r, 3), RMSE = round(RMSE, 3))
cat("\npanels b-c, calibrated gam_dynamic\n")
print(as.data.frame(bind_rows(stats(ser, "trajectory"), stats(raw, "mean series"))),
      row.names = FALSE)
cat(sprintf("prediction skill, test block: trajectory %+.3f | mean series %+.3f\n\n",
            pred_skill(ser), pred_skill(raw)))
