# Spatial redundancy of the DBO station network.
#
# How fast does predictive skill decay as stations are removed from the network? Runs the
# gradient leave-one-station-out -> leave-two -> leave-three -> leave-one-REGION-out,
# holding everything else at the canonical settings.
#
# FOLDS. Within each DBO region the stations are ordered by descending latitude and a
# SLIDING WINDOW of width k is passed along them: every run of k consecutive stations is
# held out in turn, and the model is trained on the remaining 16 - k stations of the whole
# network (other regions included). The last rung holds out an entire region at once.
#
#   k = 1   16 folds   train 15      DBO 1: 5, DBO 2: 4, DBO 3: 7 windows
#   k = 2   13 folds   train 14      DBO 1: 4, DBO 2: 3, DBO 3: 6
#   k = 3   10 folds   train 13      DBO 1: 3, DBO 2: 2, DBO 3: 5
#   region   3 folds   train 9-12    removes 5, 4 and 7 stations respectively
#
# The region rung removes a different number of stations in each fold, so it has no single
# k and sits on the axis as its own category rather than at a numeric position. Like k = 1
# it produces exactly one prediction per station-year, so there is nothing to average.
#
# Sliding rather than consecutive non-overlapping blocks, because blocks leave the
# southernmost station of each region unheld at k = 2 and four stations unheld at k = 3.
# The scored set would then change with k and a skill decline would confound "less
# training data" with "different stations being predicted". Sliding windows score ALL 16
# stations at every k, and the training set is exactly 16 - k stations throughout, so the
# x axis means one thing only.
#
# Held-out sets are spatially CONTIGUOUS by construction. That is the realistic thinning
# scenario -- a monitoring programme drops a segment of a transect, not a scattered set --
# and it is the conservative one, since the removed stations are also each other's nearest
# neighbours.
#
# TWO DESIGNS. To separate "how many stations went" from "were they adjacent", the whole
# gradient is also run with the k stations drawn WITHOUT regard to adjacency. Rather than
# sample, every within-region k-subset is ENUMERATED -- 16 / 37 / 49 folds for k = 1/2/3 --
# which removes Monte Carlo error and any arbitrary choice of replicate count. Draws stay
# inside a region, as in the contiguous design, so adjacency is the only thing that
# differs; drawing across the whole network would change region composition at the same
# time. The two designs are nested: the contiguous folds are exactly the adjacent members
# of these sets (13 of 37 at k = 2, 10 of 49 at k = 3), and they coincide exactly at k = 1
# and at the region rung, where there is only one way to choose.
#
# ENSEMBLE DEPTH. Enumeration averages far more predictions per station-year (~4.6 at
# k = 2, ~9.2 at k = 3) than the contiguous design does (1.64, 1.90), and deeper averaging
# smooths predictions whether or not the stations were adjacent. So both arms are also
# scored ENSEMBLE-FREE: one prediction per station-year drawn at random, decomposed, over
# SUBDRAWS repeats, averaged. No refitting -- the predictions already exist. If the two
# scorings agree, the design contrast is not an averaging artefact.
#
# DUPLICATE PREDICTIONS. With sliding windows a station falls in up to k windows, so it is
# predicted up to k times per year (at k = 3: SLIP4 once, SLIP3 three times). Those
# predictions are AVERAGED before scoring, as fit_gdm_dbo.R does for LOSO's cross-station
# pairs. Averaging leaves a complete 16 x 15 station-year panel at every k, so the design
# matrix, the residual df and the family set surviving MIN_RESID_DF are identical across
# rungs; pooling the raw predictions instead would weight the sum of squares by a station's
# position in the transect, and that weighting would itself change with k. The cost is a
# small ensemble effect that favours interior stations, bounded by how much the duplicate
# predictions actually differ -- reported below as their mean SD, on models that share
# 13-15 of 16 stations and are therefore strongly correlated.
#
# Everything else is canonical and matches the LOSO arm of fit_rf_dbo_ladder.R: family
# level, fourth-root biomass with zeros, the decomposed + Lat/Long model, the globally
# decomposed four-component environment, MIN_STN = 10. Skill is pooled across families and
# split by sequential orthogonal projection onto station -> year -> region:year ->
# residual. The station-trajectory term is computed because the projection needs it but is
# not the point here.
#
# The two ends of the gradient are the canonical holdouts, so they must reproduce the
# canonical family-level numbers exactly: k = 1 is LOSO (+0.373 / +0.842 / +0.580) and the
# region rung is LORO (-0.921 / +0.524 / -0.332). Both asserted below.
#
# Output: data/rf_dbo_redundancy.rds, data/rf_dbo_redundancy_preds.rds
#         (the figure is built by scripts/plot_dbo_redundancy.R, jointly with the GDM arm)

suppressMessages({
  library(tidyverse)
  library(ranger)
})

set.seed(1)
NTREE <- 2000
MIN_STN <- 10
MIN_RESID_DF <- 15
RUNGS <- c("1", "2", "3", "region")
DESIGNS <- c("contiguous", "random")
SUBDRAWS <- 20                      # repeats for the ensemble-free scoring
RESP <- function(b) b^0.25
comps <- c("spatial", "global", "regional", "residual")
CLABS <- c(o1 = "abundance", o2 = "global", o3 = "regional", o4 = "station")

# ---- data ------------------------------------------------------------------------------
env <- readRDS("data/data_dbo_zeros.rds") %>%
  distinct(StationNme, DataYear, .keep_all = TRUE) %>%
  select(-family, -biomass, -DBOreg)

sp_cols <- grep("_spatial$", names(env), value = TRUE)
vars <- sub("_spatial$", "", sp_cols)
# term order matches fit_rf_dbo_ladder.R exactly -- ranger's variable sampling depends on
# it, so a different order would shift the k = 1 numbers in the third decimal
PRED <- c("Depth", "Latitude", "Longitude",
          as.vector(t(outer(vars, comps, paste, sep = "_"))))
F_SVC <- as.formula(paste("resp ~", paste(PRED, collapse = " + ")))

d <- readRDS("data/dbo_resp_family.rds") %>%
  inner_join(env, by = c("StationNme", "DataYear")) %>%
  mutate(resp = RESP(biomass))

stn <- d %>% group_by(StationNme, DBOreg) %>%
  summarise(lat = mean(Latitude), .groups = "drop") %>%
  arrange(DBOreg, desc(lat))

cat(sprintf("%d predictors | %d stations | %d families before the taxon gate\n\n",
            length(PRED), nrow(stn), n_distinct(d$taxon)))

# ---- folds -----------------------------------------------------------------------------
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

# ---- fit -------------------------------------------------------------------------------
run_k <- function(rung, design) {
  fl <- folds_for(rung, design)
  map_dfr(sort(unique(d$taxon)), function(tx) {
    df <- filter(d, taxon == tx)
    if (n_distinct(df$StationNme[df$biomass > 0]) < MIN_STN) return(NULL)
    map_dfr(seq_along(fl), function(i) {
      out <- fl[[i]]
      tr <- filter(df, !StationNme %in% out)
      te <- filter(df,  StationNme %in% out)
      if (nrow(tr) < 10 || nrow(te) < 1) return(NULL)
      m <- ranger(F_SVC, data = tr, num.trees = NTREE, seed = 1, num.threads = 0)
      tibble(taxon = tx, DBOreg = te$DBOreg, stn = te$StationNme, year = te$DataYear,
             y = te$resp, p = as.numeric(predict(m, data = as.data.frame(te))$predictions),
             fold = i)
    })
  })
}

# each station-year contributes once (see DUPLICATE PREDICTIONS above)
dedup <- function(p) p %>% group_by(taxon, DBOreg, stn, year) %>%
  summarise(y = first(y), n_rep = n(), p_sd = if (n() > 1) sd(p) else NA_real_,
            p = mean(p), .groups = "drop")

# ---- four-component error decomposition ------------------------------------------------
seq4 <- function(v, s, yr, ry) {
  a <- anova(lm(v ~ factor(s) + factor(yr) + factor(ry)))[["Sum Sq"]]
  if (length(a) < 4)
    a <- c(a[seq_len(length(a) - 1)], rep(0, 4 - length(a)), a[length(a)])[1:4]
  a
}
skill_only <- function(p) {                       # component skills as a named vector
  r <- p %>% mutate(ry = paste(DBOreg, year)) %>% group_split(taxon) %>%
    map_dfr(function(x) {
      if (nrow(x) - (n_distinct(x$stn) + n_distinct(x$ry)) < MIN_RESID_DF) return(NULL)
      e <- x$y - x$p
      se <- seq4(e, x$stn, x$year, x$ry); so <- seq4(x$y, x$stn, x$year, x$ry)
      tibble(e1 = se[1], e2 = se[2], e3 = se[3], e4 = se[4], e_tot = sum(e^2),
             o1 = so[1], o2 = so[2], o3 = so[3], o4 = so[4],
             o_tot = sum((x$y - mean(x$y))^2))
    })
  setNames(c(1 - sum(r$e1)/sum(r$o1), 1 - sum(r$e2)/sum(r$o2), 1 - sum(r$e3)/sum(r$o3),
             1 - sum(r$e4)/sum(r$o4), 1 - sum(r$e_tot)/sum(r$o_tot)),
           c(unname(CLABS), "pooled"))
}

# ensemble-free: one prediction per station-year, drawn at random, averaged over repeats
skill_single <- function(raw, reps = SUBDRAWS) {
  if (max(count(raw, taxon, stn, year)$n) == 1) return(skill_only(raw))
  m <- map(seq_len(reps), function(i)
    skill_only(raw %>% group_by(taxon, stn, year) %>% slice_sample(n = 1) %>% ungroup()))
  colMeans(do.call(rbind, m))
}

skill_of <- function(p, rung) {
  r <- p %>% mutate(ry = paste(DBOreg, year)) %>% group_split(taxon) %>%
    map_dfr(function(x) {
      if (nrow(x) - (n_distinct(x$stn) + n_distinct(x$ry)) < MIN_RESID_DF) return(NULL)
      e <- x$y - x$p
      se <- seq4(e, x$stn, x$year, x$ry); so <- seq4(x$y, x$stn, x$year, x$ry)
      tibble(taxon = x$taxon[1], n = nrow(x),
             e1 = se[1], e2 = se[2], e3 = se[3], e4 = se[4], e_tot = sum(e^2),
             o1 = so[1], o2 = so[2], o3 = so[3], o4 = so[4],
             o_tot = sum((x$y - mean(x$y))^2), bias = nrow(x) * mean(e)^2)
    })
  bind_rows(
    map_dfr(names(CLABS), function(cc) {
      j <- sub("^o", "e", cc)
      tibble(component = CLABS[[cc]], SS_obs = sum(r[[cc]]), SSE = sum(r[[j]]))
    }),
    tibble(component = "pooled", SS_obs = sum(r$o_tot), SSE = sum(r$e_tot))) %>%
    mutate(rung = rung, skill = 1 - SSE / SS_obs, n_taxa = nrow(r), n_rows = sum(r$n),
           addit = max(abs(r$e_tot - (r$bias + r$e1 + r$e2 + r$e3 + r$e4)))) %>%
    select(rung, component, SS_obs, SSE, skill, n_taxa, n_rows, addit)
}

# ---- run -------------------------------------------------------------------------------
res <- list(); prd <- list(); ef <- list()
for (dz in DESIGNS) {
  cat(sprintf("\n--- %s ---\n", dz))
  for (rg in RUNGS) {
    # k = 1 and the region rung have one fold set only; skip the duplicate run
    if (dz == "random" && rg %in% c("1", "region")) {
      res[[paste(dz, rg)]] <- res[[paste("contiguous", rg)]] %>% mutate(design = dz)
      ef[[paste(dz, rg)]]  <- ef[[paste("contiguous", rg)]] %>% mutate(design = dz)
      cat(sprintf("%-6s | identical to the contiguous design (one way to choose)\n", rg))
      next
    }
    t0 <- Sys.time()
    fl <- folds_for(rg, dz)
    raw <- run_k(rg, dz)
    p <- dedup(raw)
    cat(sprintf("%-6s | %2d folds | train %-5s | %2d scored | %d taxa | %d station-years",
                rg, length(fl),
                paste(range(nrow(stn) - lengths(fl)), collapse = "-"),
                n_distinct(p$stn), n_distinct(p$taxon), nrow(p)))
    cat(sprintf(" | reps %.2f, dup SD %.4f (obs SD %.3f) | %.0fs\n",
                mean(p$n_rep), mean(p$p_sd, na.rm = TRUE), sd(p$y),
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    s1 <- skill_single(raw)
    res[[paste(dz, rg)]] <- skill_of(p, rg) %>% mutate(design = dz)
    ef[[paste(dz, rg)]] <- tibble(rung = rg, design = dz,
                                  component = names(s1), skill_ef = as.numeric(s1))
    prd[[paste(dz, rg)]] <- mutate(p, rung = rg, design = dz)
  }
}
res <- bind_rows(res) %>% mutate(rung = factor(rung, RUNGS),
                                 design = factor(design, DESIGNS))
ef  <- bind_rows(ef)  %>% mutate(rung = factor(rung, RUNGS),
                                 design = factor(design, DESIGNS))
prd <- bind_rows(prd)
res <- left_join(res, ef, by = c("rung", "design", "component"))
saveRDS(res, "data/rf_dbo_redundancy.rds")
saveRDS(prd, "data/rf_dbo_redundancy_preds.rds")

# the two ends of the gradient are LOSO and LORO and must match the canonical
# family-level decomposed + Lat/Long numbers
check <- function(rg, ref, lab) {
  v <- res %>% filter(rung == rg, design == "contiguous") %>%
    select(component, skill) %>% deframe()
  cat(sprintf("%-6s vs canonical %-4s: %s\n", rg, lab,
      paste(sprintf("%s %+.3f (ref %+.3f)", names(ref), v[names(ref)], ref), collapse = " | ")))
  stopifnot(all(abs(v[names(ref)] - ref) < 0.01))
}
cat("\n")
check("1",      c(abundance =  0.373, global = 0.842, regional =  0.580), "LOSO")
check("region", c(abundance = -0.921, global = 0.524, regional = -0.332), "LORO")

# ---- report -----------------------------------------------------------------------------
cat("\n=== skill along the thinning gradient ===\n")
for (dz in DESIGNS) {
  cat(sprintf("\n%s\n", dz))
  cat(sprintf("%-10s %9s %9s %9s %9s\n", "component", "k = 1", "k = 2", "k = 3", "region"))
  for (cc in c(unname(CLABS), "pooled")) {
    v <- res %>% filter(component == cc, design == dz) %>% arrange(rung) %>% pull(skill)
    cat(sprintf("%-10s %+9.3f %+9.3f %+9.3f %+9.3f\n", cc, v[1], v[2], v[3], v[4]))
  }
}

cat("\n=== contiguous minus random (negative = adjacency costs skill) ===\n")
cat(sprintf("%-10s %9s %9s\n", "component", "k = 2", "k = 3"))
for (cc in c(unname(CLABS), "pooled")) {
  w <- res %>% filter(component == cc, rung %in% c("2", "3")) %>%
    select(rung, design, skill) %>% pivot_wider(names_from = design, values_from = skill) %>%
    arrange(rung) %>% mutate(d = contiguous - random)
  cat(sprintf("%-10s %+9.3f %+9.3f\n", cc, w$d[1], w$d[2]))
}

cat("\n=== ensemble-free check: averaged predictions vs one draw per station-year ===\n")
cat(sprintf("%-10s %-11s %8s %8s %8s\n", "component", "design", "rung", "avg", "1-draw"))
res %>% filter(rung %in% c("2", "3"), component != "station") %>%
  arrange(component, design, rung) %>%
  pwalk(function(component, design, rung, skill, skill_ef, ...)
    cat(sprintf("%-10s %-11s %8s %+8.3f %+8.3f\n", component, design, rung, skill, skill_ef)))

cat("\nSS_obs / SSE:\n")
print(as.data.frame(res %>% transmute(design, rung, component, SS_obs = round(SS_obs, 1),
                                      SSE = round(SSE, 1), skill = round(skill, 3))),
      row.names = FALSE)
cat(sprintf("\nmax additivity error %.1e\n", max(res$addit)))
cat("\nsaved -> data/rf_dbo_redundancy{,_preds}.rds  (figure: scripts/plot_dbo_redundancy.R)\n")
