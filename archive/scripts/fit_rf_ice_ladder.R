# The canonical RF ladder, refitted with the sea ice variables added to the predictor set.
#
# Same machinery as fit_rf_dbo_ladder.R: three rungs (family / class / total), three model
# types (static / dynamic / decomposed + Lat-Long), and the four-component error
# decomposition, scored pooled across taxa. Holdouts are LOSO and train/test only.
#
# THE ONLY CHANGE is four extra environmental variables, added as they are and put through
# exactly the same treatment as the eleven in-situ ones:
#
#   per_ice      days >= 15% over the ice year, 1 Sep (t-1) to 31 Aug (t)
#   ice_season   length of the longest continuous ice run
#   freezeup     first day of that run, days after 1 September
#   breakup      day after its last day, day of year
#
# from data/data_sic_vars.rds (built by build_ice_vars.R). They are decomposed the same way
# the environment is -- station -> year -> region:year -> residual -- over all years for
# LOSO and within each block for train/test, so `static` sees only their station means,
# `dynamic` sees the raw values, and `svc` sees all four components.
#
# SLIP1 and SLIP2 in 2018 had no ice at all, so freezeup and breakup are undefined there.
# Those two station-years take the station's median; ice_season is 0 for them, which is
# correct rather than imputed. Two rows of 226.
#
# Output: data/rf_ice_ladder_skill.rds and a printed with-ice vs without-ice table.

suppressMessages({ library(tidyverse); library(ranger) })

set.seed(1)
NTREE <- 2000
MIN_STN <- 10; MIN_TEST_STN <- 5; MIN_YEARS <- 5; MIN_RESID_DF <- 15
RESP <- function(b) b^0.25

base  <- c("Temp","Salinity","integchla","sedchla","Ammonia","Phosphate",
           "NiTriTra","Silicate","phigte5","TOC","cn")
ICE   <- c("per_ice","ice_season","freezeup","breakup")
comps <- c("spatial","global","regional","residual")
MODELS <- c("static","dynamic","svc")
CLABS <- c(o1 = "abundance", o2 = "global", o3 = "regional", o4 = "station")
RUNGS <- c(family = "data/dbo_resp_family.rds", class = "data/dbo_resp_class.rds",
           total  = "data/dbo_resp_total.rds")

# ---- ice, imputed and decomposed ---------------------------------------------------------
ice <- readRDS("data/data_sic_vars.rds") %>%
  select(StationNme, DataYear, all_of(ICE)) %>%
  group_by(StationNme) %>%
  mutate(across(all_of(ICE), ~ ifelse(is.na(.x), median(.x, na.rm = TRUE), .x))) %>%
  ungroup()
stopifnot(!anyNA(ice))

decompose <- function(x, vars, reg) {
  stn <- factor(x$StationNme); yr <- factor(x$DataYear)
  ry  <- factor(paste(reg, x$DataYear))
  for (v in vars) {
    cx <- x[[v]] - mean(x[[v]], na.rm = TRUE)
    f1 <- fitted(lm(cx ~ stn)); f2 <- fitted(lm(cx ~ stn + yr))
    f3 <- fitted(lm(cx ~ stn + yr + ry))
    x[[v]] <- cx
    x[[paste0(v, "_spatial")]]  <- as.numeric(f1)
    x[[paste0(v, "_global")]]   <- as.numeric(f2 - f1)
    x[[paste0(v, "_regional")]] <- as.numeric(f3 - f2)
    x[[paste0(v, "_residual")]] <- as.numeric(cx - f3)
  }
  x
}

# LOSO table: one decomposition over all years
env_cv <- readRDS("data/data_dbo_zeros.rds") %>%
  distinct(StationNme, DataYear, .keep_all = TRUE) %>% select(-family, -biomass)
env_cv <- env_cv %>% inner_join(ice, by = c("StationNme","DataYear"))
env_cv <- decompose(env_cv, ICE, env_cv$DBOreg) %>% select(-DBOreg)

# train/test table: decomposed within each block
env_tt <- readRDS("data/decomp_dbo_traintest.rds") %>%
  inner_join(ice, by = c("StationNme","DataYear"))
env_tt <- bind_rows(
  decompose(filter(env_tt, set == "train"), ICE, filter(env_tt, set == "train")$DBOreg),
  decompose(filter(env_tt, set == "test"),  ICE, filter(env_tt, set == "test")$DBOreg)) %>%
  select(-DBOreg)

cat(sprintf("LOSO env %d rows, train/test env %d rows\n", nrow(env_cv), nrow(env_tt)))

# ---- model terms -------------------------------------------------------------------------
# ice_mode:
#   none      ice dropped entirely
#   all       ice treated exactly like the in-situ variables
#   temporal  ice enters the decomposed model through its global, regional and residual
#             components ONLY -- its _spatial component is withheld, so ice can speak about
#             when things change but not about where stations sit on the ice gradient. The
#             in-situ variables keep all four components. Only the decomposed model has
#             components to withhold, so this mode applies to `svc` alone.
TEMP_COMPS <- c("global", "regional", "residual")
terms_for <- function(e, ice_mode) {
  v   <- sub("_spatial$", "", grep("_spatial$", names(e), value = TRUE))
  env <- setdiff(v, ICE)
  ice_here <- if (ice_mode == "none") character(0) else ICE
  svc_terms <- c("Depth", "Latitude", "Longitude",
                 as.vector(t(outer(env, comps, paste, sep = "_"))),
                 if (ice_mode == "all")
                   as.vector(t(outer(ICE, comps, paste, sep = "_")))
                 else if (ice_mode == "temporal")
                   as.vector(t(outer(ICE, TEMP_COMPS, paste, sep = "_"))))
  vv <- c(env, ice_here)
  list(vars = vv, sp = paste0(vv, "_spatial"),
       static  = c("Depth", paste0(vv, "_spatial")),
       dynamic = c("Depth", vv),
       svc     = svc_terms)
}

fml <- function(r) as.formula(paste("resp ~", paste(r, collapse = " + ")))
rf  <- function(f, d) ranger(f, data = d, num.trees = NTREE, seed = 1, num.threads = 0)
pr  <- function(m, nd) as.numeric(predict(m, data = as.data.frame(nd))$predictions)

fit_models <- function(tr, te, tm, mods) {
  out <- list()
  if ("static"  %in% mods) { te_st <- te; te_st[tm$sp] <- te[tm$vars]
                             out$static <- pr(rf(fml(tm$static), tr), te_st) }
  if ("dynamic" %in% mods) out$dynamic <- pr(rf(fml(tm$dynamic), tr), te)
  if ("svc"     %in% mods) out$svc     <- pr(rf(fml(tm$svc),     tr), te)
  out
}

fit_loso <- function(rsp, tm, mods) {
  d <- inner_join(rsp, env_cv, by = c("StationNme","DataYear")) %>% mutate(resp = RESP(biomass))
  map_dfr(sort(unique(d$taxon)), function(tx) {
    df <- filter(d, taxon == tx)
    if (n_distinct(df$StationNme[df$biomass > 0]) < MIN_STN) return(NULL)
    map_dfr(sort(unique(df$StationNme)), function(g) {
      tr <- filter(df, StationNme != g); te <- filter(df, StationNme == g)
      if (nrow(tr) < 10 || nrow(te) < 1) return(NULL)
      p <- fit_models(tr, te, tm, mods)
      obs <- tibble(taxon = tx, DBOreg = te$DBOreg, stn = te$StationNme,
                    year = te$DataYear, y = te$resp)
      map_dfr(mods, function(m) mutate(obs, model = m, p = p[[m]]))
    })
  })
}

fit_tt <- function(rsp, tm, mods) {
  d <- inner_join(rsp, env_tt, by = c("StationNme","DataYear")) %>% mutate(resp = RESP(biomass))
  tr_all <- filter(d, set == "train"); te_all <- filter(d, set == "test")
  map_dfr(sort(unique(tr_all$taxon)), function(tx) {
    tr <- filter(tr_all, taxon == tx)
    te <- filter(te_all, taxon == tx) %>%
      filter(StationNme %in% unique(tr$StationNme[tr$biomass > 0])) %>%
      group_by(StationNme) %>% filter(sum(biomass > 0) >= MIN_YEARS) %>% ungroup()
    if (n_distinct(tr$StationNme[tr$biomass > 0]) < MIN_STN ||
        n_distinct(te$StationNme) < MIN_TEST_STN) return(NULL)
    p <- fit_models(tr, te, tm, mods)
    obs <- tibble(taxon = tx, DBOreg = te$DBOreg, stn = te$StationNme,
                  year = te$DataYear, y = te$resp)
    map_dfr(mods, function(m) mutate(obs, model = m, p = p[[m]]))
  })
}

# ---- four-component decomposition of the error --------------------------------------------
seq4 <- function(v, stn, yr, ry) {
  a <- anova(lm(v ~ factor(stn) + factor(yr) + factor(ry)))[["Sum Sq"]]
  if (length(a) < 4) a <- c(a[seq_len(length(a)-1)], rep(0, 4-length(a)), a[length(a)])[1:4]
  a
}
skill_tab <- function(p, rung, holdout, ice_lab, mods) {
  map_dfr(mods, function(m) {
    r <- p %>% filter(model == m) %>% mutate(ry = paste(DBOreg, year)) %>%
      group_split(taxon) %>% map_dfr(function(t) {
        if (nrow(t) - (n_distinct(t$stn) + n_distinct(t$ry)) < MIN_RESID_DF) return(NULL)
        e <- t$y - t$p
        se <- seq4(e, t$stn, t$year, t$ry); so <- seq4(t$y, t$stn, t$year, t$ry)
        tibble(e1=se[1],e2=se[2],e3=se[3],e4=se[4],
               o1=so[1],o2=so[2],o3=so[3],o4=so[4])
      })
    if (!nrow(r)) return(NULL)
    map_dfr(names(CLABS), function(k) {
      j <- sub("^o","e",k)
      tibble(rung = rung, holdout = holdout, ice = ice_lab, model = m,
             component = CLABS[[k]], skill = 1 - sum(r[[j]]) / sum(r[[k]]),
             n_taxa = nrow(r))
    })
  })
}

# ---- run -----------------------------------------------------------------------------------
CONDS <- list(
  `no ice`            = list(mode = "none",     mods = MODELS),
  `ice all comps`     = list(mode = "all",      mods = MODELS),
  `ice temporal only` = list(mode = "temporal", mods = "svc"))

res <- imap_dfr(CONDS, function(cd, lab) {
  tm_cv <- terms_for(env_cv, cd$mode); tm_tt <- terms_for(env_tt, cd$mode)
  cat(sprintf("\n%-18s LOSO svc %3d predictors | train/test svc %3d | models: %s\n", lab,
              length(tm_cv$svc), length(tm_tt$svc), paste(cd$mods, collapse = "/")))
  map_dfr(names(RUNGS), function(rg) {
    rsp <- readRDS(RUNGS[[rg]])
    bind_rows(skill_tab(fit_loso(rsp, tm_cv, cd$mods), rg, "LOSO",       lab, cd$mods),
              skill_tab(fit_tt(rsp,   tm_tt, cd$mods), rg, "Train/test", lab, cd$mods))
  })
})
saveRDS(res, "data/rf_ice_ladder_skill.rds")

# ---- table -----------------------------------------------------------------------------------
MOD <- c(static = "Static", dynamic = "Dynamic", svc = "Decomposed + Lat/Long")
CMP <- c("abundance", "global", "regional", "station")
out <- res %>%
  mutate(model = factor(MOD[model], MOD), component = factor(component, CMP)) %>%
  select(rung, holdout, model, component, ice, skill) %>%
  pivot_wider(names_from = ice, values_from = skill) %>%
  arrange(rung, holdout, model, component)

cat("\n\n##### DECOMPOSED + Lat/Long: the three ice treatments #####\n")
for (rg in names(RUNGS)) {
  cat(sprintf("\n--- %s rung ---\n", rg))
  print(as.data.frame(out %>% filter(rung == rg, model == MOD[["svc"]]) %>%
    transmute(holdout, component,
              `no ice` = round(`no ice`, 3),
              `ice all` = round(`ice all comps`, 3),
              `ice temporal` = round(`ice temporal only`, 3),
              `temporal - none` = round(`ice temporal only` - `no ice`, 3),
              `temporal - all`  = round(`ice temporal only` - `ice all comps`, 3))),
    row.names = FALSE)
}

cat("\n\n##### static and dynamic, no ice vs ice all components #####\n")
for (rg in names(RUNGS)) {
  cat(sprintf("\n--- %s rung ---\n", rg))
  print(as.data.frame(out %>% filter(rung == rg, model != MOD[["svc"]]) %>%
    transmute(holdout, model, component, `no ice` = round(`no ice`, 3),
              `ice all` = round(`ice all comps`, 3),
              diff = round(`ice all comps` - `no ice`, 3))), row.names = FALSE)
}

cat("\n\n=== decomposed model: does withholding the spatial ice component help? ===\n")
print(as.data.frame(out %>% filter(model == MOD[["svc"]]) %>%
  group_by(holdout, component) %>%
  summarise(n = n(),
            better_than_none = sum(`ice temporal only` > `no ice`),
            better_than_all  = sum(`ice temporal only` > `ice all comps`),
            med_vs_none = round(median(`ice temporal only` - `no ice`), 3),
            med_vs_all  = round(median(`ice temporal only` - `ice all comps`), 3),
            .groups = "drop")), row.names = FALSE)
