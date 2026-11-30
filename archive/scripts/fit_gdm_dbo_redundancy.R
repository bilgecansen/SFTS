# Spatial redundancy of the DBO station network, community-turnover version.
#
# The GDM companion to scripts/fit_rf_dbo_redundancy.R: how fast does spatial-turnover
# skill decay as stations leave the network? Same gradient, same two fold designs.
#
#   rung      contiguous folds        random folds      training stations
#   k = 1            16                     16                15
#   k = 2            13                     37                14
#   k = 3            10                     49                13
#   region            3                      3               9-12
#
# CONTIGUOUS: within each region, stations ordered by descending latitude and a sliding
# window of width k passed along them, so the removed stations are neighbours.
# RANDOM: every within-region k-subset enumerated, so adjacency is the only difference.
# The two coincide at k = 1 and at the region rung, where there is one way to choose.
#
# Model: the canonical spatial-turnover GDM from fit_gdm_dbo.R -- same-year, different-
# station pairs, 11 raw environmental variables + Depth, geographic distance as an
# I-spline, Bray-Curtis on fourth-root biomass across 57 families.
#
# Holding out a set S removes every pair touching S from training; all of those pairs are
# then the test set, whether one member or both are in S. Pooled across folds within a
# rung, the deduped test set is therefore the same 1609 pairs at every rung -- 491
# within-region, 1118 cross-region -- so SS_obs is identical across the gradient and the
# curves are directly comparable.
#
# Reported for all pairs and split within-region / cross-region, matching the canonical
# GDM figures, which are already split by region pair because the two classes behave very
# differently (within DBO 3 +0.49, cross-region near zero or negative).
#
# A pair is tested by several folds (2.0, 3.0, 3.3 times on average; up to 6), so
# predictions are averaged per pair before scoring, as fit_gdm_dbo.R does for LOSO. The
# random arm averages more deeply than the contiguous arm, so both are also scored with a
# single randomly drawn prediction per pair (SUBDRAWS repeats, averaged) to show the
# comparison does not rest on that.
#
# k = 1 is LOSO and must reproduce the canonical spatial-turnover number (+0.566,
# r 0.754). Asserted below.
#
# Output: data/gdm_dbo_redundancy.rds, data/gdm_dbo_redundancy_preds.rds
#         (the figure is built by scripts/plot_dbo_redundancy.R, jointly with the RF arm)

suppressMessages({
  library(gdm)
  library(tidyverse)
  library(vegan)
})

set.seed(1)
base <- c("Temp", "Salinity", "integchla", "sedchla", "Ammonia", "Phosphate",
          "NiTriTra", "Silicate", "phigte5", "TOC", "cn")
VARS <- c(base, "Depth")
RUNGS <- c("1", "2", "3", "region")
DESIGNS <- c("contiguous", "random")
SUBDRAWS <- 20

z <- readRDS("data/data_dbo_zeros.rds")

key <- z %>% distinct(StationNme, DataYear) %>% arrange(StationNme, DataYear)
sites <- z %>% distinct(StationNme, DataYear, .keep_all = TRUE) %>%
  select(StationNme, DataYear, DBOreg, Latitude, Longitude, Depth, all_of(base))
sord <- key %>% inner_join(sites, by = c("StationNme", "DataYear")) %>% as.data.frame()

comm <- readRDS("data/dbo_resp_family.rds") %>% mutate(v = biomass^0.25) %>%
  select(StationNme, DataYear, taxon, v) %>%
  pivot_wider(names_from = taxon, values_from = v, values_fill = 0) %>%
  right_join(key, by = c("StationNme", "DataYear")) %>%
  arrange(StationNme, DataYear) %>% mutate(across(-(1:2), ~ replace_na(.x, 0)))
stopifnot(identical(paste(comm$StationNme, comm$DataYear),
                    paste(sord$StationNme, sord$DataYear)))
D <- as.matrix(vegdist(as.matrix(comm[, -(1:2)]), method = "bray"))

ij <- t(combn(nrow(sord), 2))
pairs_all <- tibble(ki = ij[, 1], kj = ij[, 2],
    distance = D[cbind(ij[, 1], ij[, 2])],
    s1 = sord$StationNme[ki], s2 = sord$StationNme[kj],
    y1 = sord$DataYear[ki],   y2 = sord$DataYear[kj],
    r1 = sord$DBOreg[ki],     r2 = sord$DBOreg[kj]) %>%
  filter(y1 == y2, s1 != s2, is.finite(distance)) %>%
  mutate(pair_id = paste(ki, kj),
         kind = ifelse(r1 == r2, "Within region", "Between regions"))

cat(sprintf("%d spatial pairs | %d within-region, %d cross-region | %d stations\n\n",
            nrow(pairs_all), sum(pairs_all$kind == "Within region"),
            sum(pairs_all$kind == "Between regions"), n_distinct(sord$StationNme)))

# ---- folds -----------------------------------------------------------------------------
stn <- z %>% group_by(StationNme, DBOreg) %>%
  summarise(lat = mean(Latitude), .groups = "drop") %>% arrange(DBOreg, desc(lat))

windows <- function(v, k) {
  n <- length(v); if (n < k) return(list())
  map(seq_len(n - k + 1), function(i) v[i:(i + k - 1)])
}
folds_for <- function(rung, design = "contiguous") {
  by_reg <- group_split(stn, DBOreg)
  if (rung == "region") return(map(by_reg, function(x) x$StationNme))
  k <- as.integer(rung)
  gen <- if (design == "contiguous") function(v) windows(v, k)
         else function(v) if (length(v) < k) list() else combn(v, k, simplify = FALSE)
  list_flatten(map(by_reg, function(x) gen(x$StationNme)))
}

# ---- gdm plumbing (rownames MUST be reset; gdm() segfaults on mangled ones) -------------
gdm_table <- function(pr, vars) {
  v1 <- sord[pr$ki, vars, drop = FALSE]; names(v1) <- paste0("s1.", vars)
  v2 <- sord[pr$kj, vars, drop = FALSE]; names(v2) <- paste0("s2.", vars)
  rownames(v1) <- NULL; rownames(v2) <- NULL
  out <- data.frame(distance = pr$distance, weights = 1,
    s1.xCoord = sord$Longitude[pr$ki], s1.yCoord = sord$Latitude[pr$ki],
    s2.xCoord = sord$Longitude[pr$kj], s2.yCoord = sord$Latitude[pr$kj],
    v1, v2, check.names = FALSE)
  rownames(out) <- NULL
  class(out) <- c("gdmData", "data.frame")
  out
}

fit_fold <- function(S) {
  a <- pairs_all$s1 %in% S; b <- pairs_all$s2 %in% S
  trp <- pairs_all[!a & !b, ]; tep <- pairs_all[a | b, ]
  if (nrow(trp) < 60 || nrow(tep) < 5) return(NULL)
  vars <- VARS[map_lgl(VARS, function(v)
    sd(c(sord[[v]][trp$ki], sord[[v]][trp$kj]), na.rm = TRUE) > 1e-10)]
  m <- tryCatch(gdm(gdm_table(trp, vars), geo = TRUE), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  p <- tryCatch(predict(m, gdm_table(tep, vars)), error = function(e) NULL)
  if (is.null(p)) return(NULL)
  tibble(pair_id = tep$pair_id, kind = tep$kind,
         # region of a within-region pair, NA for cross-region: lets the per-region
         # figure (scripts/plot_dbo_redundancy_region.R) split without refitting
         reg = ifelse(tep$r1 == tep$r2, tep$r1, NA_character_),
         obs = tep$distance, pred = as.numeric(p), n_train = nrow(trp))
}

sk <- function(o, p) 1 - sum((o - p)^2) / sum((o - mean(o))^2)
score <- function(u) bind_rows(
  tibble(kind = "All pairs", n = nrow(u), skill = sk(u$obs, u$pred),
         r = cor(u$obs, u$pred)),
  u %>% group_by(kind) %>%
    summarise(n = n(), skill = sk(obs, pred), r = cor(obs, pred), .groups = "drop"))

# ---- run --------------------------------------------------------------------------------
res <- list(); prd <- list()
for (dz in DESIGNS) {
  cat(sprintf("\n--- %s ---\n", dz))
  for (rg in RUNGS) {
    if (dz == "random" && rg %in% c("1", "region")) {
      res[[paste(dz, rg)]] <- res[[paste("contiguous", rg)]] %>% mutate(design = dz)
      cat(sprintf("%-7s | identical to the contiguous design\n", rg)); next
    }
    t0 <- Sys.time()
    fl <- folds_for(rg, dz)
    raw <- map_dfr(fl, fit_fold)
    u <- raw %>% group_by(pair_id) %>%
      summarise(kind = first(kind), reg = first(reg), obs = first(obs), n_rep = n(),
                pred = mean(pred), .groups = "drop")
    # ensemble-free: one prediction per pair, drawn at random, averaged over repeats
    ef <- map_dfr(seq_len(SUBDRAWS), function(i)
      raw %>% group_by(pair_id) %>% slice_sample(n = 1) %>% ungroup() %>% score()) %>%
      group_by(kind) %>% summarise(skill_ef = mean(skill), .groups = "drop")
    cat(sprintf("%-7s | %2d folds | %5d fits->preds | %4d pairs | reps %.2f | %.0fs\n",
                rg, length(fl), nrow(raw), nrow(u), mean(u$n_rep),
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    res[[paste(dz, rg)]] <- score(u) %>% left_join(ef, by = "kind") %>%
      mutate(rung = rg, design = dz)
    prd[[paste(dz, rg)]] <- mutate(u, rung = rg, design = dz)
  }
}
res <- bind_rows(res) %>% mutate(rung = factor(rung, RUNGS), design = factor(design, DESIGNS))
saveRDS(res, "data/gdm_dbo_redundancy.rds")
saveRDS(bind_rows(prd), "data/gdm_dbo_redundancy_preds.rds")

# k = 1 is LOSO and must match the canonical spatial-turnover number
a <- res %>% filter(rung == "1", design == "contiguous", kind == "All pairs")
cat(sprintf("\nk = 1 vs canonical LOSO: skill %+.3f (ref +0.566) | r %+.3f (ref +0.754)\n",
            a$skill, a$r))
stopifnot(abs(a$skill - 0.566) < 0.01, abs(a$r - 0.754) < 0.01)

# ---- report ------------------------------------------------------------------------------
cat("\n=== spatial-turnover skill along the thinning gradient ===\n")
for (dz in DESIGNS) {
  cat(sprintf("\n%s\n%-17s %9s %9s %9s %9s\n", dz, "pairs", "k = 1", "k = 2", "k = 3", "region"))
  for (kk in c("All pairs", "Within region", "Between regions")) {
    v <- res %>% filter(kind == kk, design == dz) %>% arrange(rung) %>% pull(skill)
    cat(sprintf("%-17s %+9.3f %+9.3f %+9.3f %+9.3f\n", kk, v[1], v[2], v[3], v[4]))
  }
}
cat("\n=== contiguous minus random (negative = adjacency costs skill) ===\n")
cat(sprintf("%-17s %9s %9s\n", "pairs", "k = 2", "k = 3"))
for (kk in c("All pairs", "Within region", "Between regions")) {
  w <- res %>% filter(kind == kk, rung %in% c("2", "3")) %>%
    select(rung, design, skill) %>% pivot_wider(names_from = design, values_from = skill) %>%
    arrange(rung) %>% mutate(d = contiguous - random)
  cat(sprintf("%-17s %+9.3f %+9.3f\n", kk, w$d[1], w$d[2]))
}
cat("\n=== averaged vs one draw per pair ===\n")
print(as.data.frame(res %>% filter(rung %in% c("2", "3")) %>%
        transmute(kind, design, rung, avg = round(skill, 3), one_draw = round(skill_ef, 3))),
      row.names = FALSE)
cat("\nsaved -> data/gdm_dbo_redundancy{,_preds}.rds  (figure: scripts/plot_dbo_redundancy.R)\n")
