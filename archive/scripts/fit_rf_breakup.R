# Decomposed + Lat/Long, with and without the temporal components of ice breakup.
#
#   env only        Depth, Latitude, Longitude and all four components of every in-situ
#                   variable. The canonical decomposed model.
#   env + breakup   the same, plus breakup_global, breakup_regional and breakup_residual.
#
# breakup only, and its TEMPORAL components only. The other ice variables are excluded
# because within stations breakup and freezeup are close to independent (r = -0.22) but
# adding all four dilutes: on the train/test global trajectory at the total rung, breakup
# alone gives +0.446 and all four together give +0.183. breakup_spatial is excluded because
# between stations the ice variables correlate 0.77-0.97 with each other and 0.99 with
# latitude, so a spatial ice term is a re-labelling of position that Lat/Long already carry.
#
# CAVEAT ON SELECTION. breakup was chosen after seeing four candidates scored on the test
# block. It is defensible on mechanism -- early retreat, longer open-water production,
# export to the bed -- but the choice was not blind, and a variable correlated 0.95 with
# persistence flipped that variable's global-trajectory skill from +0.71 to -0.88. Treat
# these numbers as provisional until the definition is perturbed.
#
# Four-component skill, pooled across taxa, three rungs, LOSO and train/test.
#
# Output: data/rf_breakup_skill.rds

suppressMessages({ library(tidyverse); library(ranger) })

set.seed(1)
NTREE <- 2000
MIN_STN <- 10; MIN_TEST_STN <- 5; MIN_YEARS <- 5; MIN_RESID_DF <- 15
RESP <- function(b) b^0.25

BU    <- "breakup"
TCOMP <- c("global", "regional", "residual")
comps <- c("spatial", TCOMP)
MODELS <- c("env", "env_bu")
CLABS <- c(o1 = "abundance", o2 = "global", o3 = "regional", o4 = "station")
RUNGS <- c(family = "data/dbo_resp_family.rds", class = "data/dbo_resp_class.rds",
           total  = "data/dbo_resp_total.rds")

ice <- readRDS("data/data_sic_vars.rds") %>% select(StationNme, DataYear, all_of(BU)) %>%
  group_by(StationNme) %>%
  mutate(breakup = ifelse(is.na(breakup), median(breakup, na.rm = TRUE), breakup)) %>%
  ungroup()

decompose <- function(x, v, reg) {
  stn <- factor(x$StationNme); yr <- factor(x$DataYear); ry <- factor(paste(reg, x$DataYear))
  cx <- x[[v]] - mean(x[[v]], na.rm = TRUE)
  f1 <- fitted(lm(cx ~ stn)); f2 <- fitted(lm(cx ~ stn + yr))
  f3 <- fitted(lm(cx ~ stn + yr + ry))
  x[[paste0(v, "_global")]]   <- as.numeric(f2 - f1)
  x[[paste0(v, "_regional")]] <- as.numeric(f3 - f2)
  x[[paste0(v, "_residual")]] <- as.numeric(cx - f3)
  x
}

env_cv <- readRDS("data/data_dbo_zeros.rds") %>%
  distinct(StationNme, DataYear, .keep_all = TRUE) %>% select(-family, -biomass) %>%
  inner_join(ice, by = c("StationNme", "DataYear"))
env_cv <- decompose(env_cv, BU, env_cv$DBOreg) %>% select(-DBOreg)

env_tt <- readRDS("data/decomp_dbo_traintest.rds") %>%
  inner_join(ice, by = c("StationNme", "DataYear"))
env_tt <- bind_rows(
  decompose(filter(env_tt, set == "train"), BU, filter(env_tt, set == "train")$DBOreg),
  decompose(filter(env_tt, set == "test"),  BU, filter(env_tt, set == "test")$DBOreg)) %>%
  select(-DBOreg)

terms_for <- function(e) {
  v <- setdiff(sub("_spatial$", "", grep("_spatial$", names(e), value = TRUE)), BU)
  base <- c("Depth", "Latitude", "Longitude",
            as.vector(t(outer(v, comps, paste, sep = "_"))))
  list(env = base, env_bu = c(base, paste0(BU, "_", TCOMP)))
}
TM_CV <- terms_for(env_cv); TM_TT <- terms_for(env_tt)
cat(sprintf("LOSO: env %d predictors, env+breakup %d | train/test: env %d, env+breakup %d\n",
            length(TM_CV$env), length(TM_CV$env_bu),
            length(TM_TT$env), length(TM_TT$env_bu)))

fml <- function(r) as.formula(paste("resp ~", paste(r, collapse = " + ")))
rf  <- function(f, d) ranger(f, data = d, num.trees = NTREE, seed = 1, num.threads = 0)
pr  <- function(m, nd) as.numeric(predict(m, data = as.data.frame(nd))$predictions)
fit_both <- function(tr, te, tm) set_names(map(MODELS, ~ pr(rf(fml(tm[[.x]]), tr), te)), MODELS)

fit_loso <- function(rsp) {
  d <- inner_join(rsp, env_cv, by = c("StationNme", "DataYear")) %>% mutate(resp = RESP(biomass))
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
  d <- inner_join(rsp, env_tt, by = c("StationNme", "DataYear")) %>% mutate(resp = RESP(biomass))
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

seq4 <- function(v, stn, yr, ry) {
  a <- anova(lm(v ~ factor(stn) + factor(yr) + factor(ry)))[["Sum Sq"]]
  if (length(a) < 4) a <- c(a[seq_len(length(a)-1)], rep(0, 4-length(a)), a[length(a)])[1:4]
  a
}
skill_tab <- function(p, rung, holdout) {
  map_dfr(MODELS, function(m) {
    r <- p %>% filter(model == m) %>% mutate(ry = paste(DBOreg, year)) %>%
      group_split(taxon) %>% map_dfr(function(t) {
        if (nrow(t) - (n_distinct(t$stn) + n_distinct(t$ry)) < MIN_RESID_DF) return(NULL)
        e <- t$y - t$p
        se <- seq4(e, t$stn, t$year, t$ry); so <- seq4(t$y, t$stn, t$year, t$ry)
        tibble(e1=se[1],e2=se[2],e3=se[3],e4=se[4],o1=so[1],o2=so[2],o3=so[3],o4=so[4])
      })
    map_dfr(names(CLABS), function(k) {
      j <- sub("^o","e",k)
      tibble(rung = rung, holdout = holdout, model = m, component = CLABS[[k]],
             skill = 1 - sum(r[[j]]) / sum(r[[k]]), n_taxa = nrow(r))
    })
  })
}

res <- map_dfr(names(RUNGS), function(rg) {
  cat(sprintf("  %s\n", rg))
  rsp <- readRDS(RUNGS[[rg]])
  bind_rows(skill_tab(fit_loso(rsp), rg, "LOSO"),
            skill_tab(fit_tt(rsp),   rg, "Train/test"))
})
saveRDS(res, "data/rf_breakup_skill.rds")

CMP <- c("abundance", "global", "regional", "station")
out <- res %>% mutate(component = factor(component, CMP)) %>%
  select(rung, holdout, component, model, skill) %>%
  pivot_wider(names_from = model, values_from = skill) %>%
  mutate(diff = env_bu - env) %>%
  arrange(holdout, rung, component)

cat("\n=== decomposed + Lat/Long: environment only vs environment + breakup ===\n\n")
print(as.data.frame(out %>% transmute(holdout, rung, component,
  `env only` = round(env, 3), `env + breakup` = round(env_bu, 3),
  diff = round(diff, 3))), row.names = FALSE)

cat("\n=== summary by component ===\n")
print(as.data.frame(out %>% group_by(holdout, component) %>%
  summarise(n = n(), better = sum(diff > 0), median_diff = round(median(diff), 3),
            best = round(max(diff), 3), worst = round(min(diff), 3), .groups = "drop")),
  row.names = FALSE)
