# Predictions for the two-model version of the main RF figures.
#
# Fits exactly two models, at all three rungs, under LOSO and train/test, and saves the
# predictions so plot_dbo_main_ice.R can repartition them the same way plot_dbo_main.R
# repartitions the canonical ladder.
#
#   decomposed + Lat/Long   the usual model: Depth, Latitude, Longitude and all four
#                           components of every in-situ variable. No ice.
#
#   ice only                region identity plus the GLOBAL, REGIONAL and RESIDUAL
#                           components of the ice variables -- no environment, no
#                           coordinates, and no ice_*_spatial. This is the structure that
#                           produced the top row of dbo_ice_global_trajectory.png, which
#                           used region + the three temporal components of persistence.
#                           It now carries all four ice variables in that form rather than
#                           persistence alone; set ICE <- "per_ice" for the original.
#
# Ice comes from data/data_sic_vars.rds (corrected ice year, longest-run events) and is
# decomposed over all years for LOSO and within each block for train/test, as everything
# else is. SLIP1 and SLIP2 in 2018 had no ice, so their freezeup and breakup take the
# station median.
#
# Output: data/rf_ice_main_preds.rds

suppressMessages({ library(tidyverse); library(ranger) })

set.seed(1)
NTREE <- 2000
MIN_STN <- 10; MIN_TEST_STN <- 5; MIN_YEARS <- 5
RESP <- function(b) b^0.25

ICE   <- c("per_ice", "ice_season", "freezeup", "breakup")
TCOMP <- c("global", "regional", "residual")
comps <- c("spatial", TCOMP)
RUNGS <- c(family = "data/dbo_resp_family.rds", class = "data/dbo_resp_class.rds",
           total  = "data/dbo_resp_total.rds")

ice <- readRDS("data/data_sic_vars.rds") %>%
  select(StationNme, DataYear, all_of(ICE)) %>% group_by(StationNme) %>%
  mutate(across(all_of(ICE), ~ ifelse(is.na(.x), median(.x, na.rm = TRUE), .x))) %>% ungroup()

decompose <- function(x, vars, reg) {
  stn <- factor(x$StationNme); yr <- factor(x$DataYear); ry <- factor(paste(reg, x$DataYear))
  for (v in vars) {
    cx <- x[[v]] - mean(x[[v]], na.rm = TRUE)
    f1 <- fitted(lm(cx ~ stn)); f2 <- fitted(lm(cx ~ stn + yr))
    f3 <- fitted(lm(cx ~ stn + yr + ry))
    x[[paste0(v, "_spatial")]]  <- as.numeric(f1)
    x[[paste0(v, "_global")]]   <- as.numeric(f2 - f1)
    x[[paste0(v, "_regional")]] <- as.numeric(f3 - f2)
    x[[paste0(v, "_residual")]] <- as.numeric(cx - f3)
  }
  x
}

env_cv <- readRDS("data/data_dbo_zeros.rds") %>%
  distinct(StationNme, DataYear, .keep_all = TRUE) %>% select(-family, -biomass) %>%
  inner_join(ice, by = c("StationNme", "DataYear"))
env_cv <- decompose(env_cv, ICE, env_cv$DBOreg) %>% select(-DBOreg)

env_tt <- readRDS("data/decomp_dbo_traintest.rds") %>%
  inner_join(ice, by = c("StationNme", "DataYear"))
env_tt <- bind_rows(
  decompose(filter(env_tt, set == "train"), ICE, filter(env_tt, set == "train")$DBOreg),
  decompose(filter(env_tt, set == "test"),  ICE, filter(env_tt, set == "test")$DBOreg)) %>%
  select(-DBOreg)

terms_for <- function(e) {
  v   <- sub("_spatial$", "", grep("_spatial$", names(e), value = TRUE))
  env <- setdiff(v, ICE)
  list(svc = c("Depth", "Latitude", "Longitude",
               as.vector(t(outer(env, comps, paste, sep = "_")))),
       ice = c("reg", as.vector(t(outer(ICE, TCOMP, paste, sep = "_")))))
}
TM_CV <- terms_for(env_cv); TM_TT <- terms_for(env_tt)
MODELS <- c("svc", "ice")
cat(sprintf("LOSO: svc %d predictors, ice %d | train/test: svc %d, ice %d\n",
            length(TM_CV$svc), length(TM_CV$ice), length(TM_TT$svc), length(TM_TT$ice)))

fml <- function(r) as.formula(paste("resp ~", paste(r, collapse = " + ")))
rf  <- function(f, d) ranger(f, data = d, num.trees = NTREE, seed = 1, num.threads = 0)
pr  <- function(m, nd) as.numeric(predict(m, data = as.data.frame(nd))$predictions)
fit_both <- function(tr, te, tm)
  set_names(map(MODELS, ~ pr(rf(fml(tm[[.x]]), tr), te)), MODELS)

fit_loso <- function(rsp) {
  d <- inner_join(rsp, env_cv, by = c("StationNme", "DataYear")) %>%
    mutate(resp = RESP(biomass), reg = factor(DBOreg))
  map_dfr(sort(unique(d$taxon)), function(tx) {
    df <- filter(d, taxon == tx)
    if (n_distinct(df$StationNme[df$biomass > 0]) < MIN_STN) return(NULL)
    map_dfr(sort(unique(df$StationNme)), function(g) {
      tr <- filter(df, StationNme != g); te <- filter(df, StationNme == g)
      if (nrow(tr) < 10 || nrow(te) < 1) return(NULL)
      p <- fit_both(tr, te, TM_CV)
      obs <- tibble(taxon = tx, DBOreg = te$DBOreg, stn = te$StationNme,
                    year = te$DataYear, y = te$resp)
      map_dfr(MODELS, function(m) mutate(obs, model = m, p = p[[m]]))
    })
  })
}

fit_tt <- function(rsp) {
  d <- inner_join(rsp, env_tt, by = c("StationNme", "DataYear")) %>%
    mutate(resp = RESP(biomass), reg = factor(DBOreg))
  tr_all <- filter(d, set == "train"); te_all <- filter(d, set == "test")
  map_dfr(sort(unique(tr_all$taxon)), function(tx) {
    tr <- filter(tr_all, taxon == tx)
    te <- filter(te_all, taxon == tx) %>%
      filter(StationNme %in% unique(tr$StationNme[tr$biomass > 0])) %>%
      group_by(StationNme) %>% filter(sum(biomass > 0) >= MIN_YEARS) %>% ungroup()
    if (n_distinct(tr$StationNme[tr$biomass > 0]) < MIN_STN ||
        n_distinct(te$StationNme) < MIN_TEST_STN) return(NULL)
    p <- fit_both(tr, te, TM_TT)
    obs <- tibble(taxon = tx, DBOreg = te$DBOreg, stn = te$StationNme,
                  year = te$DataYear, y = te$resp)
    map_dfr(MODELS, function(m) mutate(obs, model = m, p = p[[m]]))
  })
}

preds <- map_dfr(names(RUNGS), function(rg) {
  cat(sprintf("  %s\n", rg))
  rsp <- readRDS(RUNGS[[rg]])
  bind_rows(mutate(fit_loso(rsp), holdout = "LOSO"),
            mutate(fit_tt(rsp),   holdout = "Train/test")) %>% mutate(rung = rg)
})
saveRDS(preds, "data/rf_ice_main_preds.rds")
cat(sprintf("\n%d rows -> data/rf_ice_main_preds.rds\n", nrow(preds)))
print(as.data.frame(preds %>% count(rung, holdout, model) %>%
  pivot_wider(names_from = model, values_from = n)), row.names = FALSE)
