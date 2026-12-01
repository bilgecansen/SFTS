# 05  Alpha richness
#
# Family richness -- the number of families with biomass > 0 in the station-year's grab, counted
# over all 226 families -- through the five models (rf_static, rf_dynamic, rf_svc, gam_static,
# gam_dynamic), trained on 2000-2012 and predicted for 2013-2019. NOT fourth-root transformed:
# the fourth root was chosen to fix biomass skew (17.6 -> 2.0), and richness is already
# near-symmetric (skew -0.24, 17-49 families), so it is modelled as the count itself.
#
# Also saves LEAVE-ONE-OUT predictions of gam_dynamic for the training years, which fig4 draws
# for 2000-2012. A GAM has no out-of-bag predictions, so each of the 131 training station-years
# is predicted by a gam_dynamic fitted to the other 130, with the same settings as the main fit.
#
# Input   data/dbo_richness.csv                richness per station-year
#         data/decomp_dbo_traintest.rds        from 01, via setup_env()
#         data/dbo_env.csv                     breakup, via setup_env()
# Output  data/alpha_richness_preds.rds        test-block predictions: station-year x model
#         data/alpha_richness_skill.rds        four-component skill per model
#         data/alpha_richness_train_loo.rds    training-year leave-one-out predictions, gam_dynamic
#
# Models, gates and skill are defined in scripts/functions.R.

source("scripts/functions.R")
E <- setup_env()

d <- rd("dbo_richness.csv") %>% mutate(taxon = "Richness")
res <- fit_response(d, rung = "richness", col = "richness", resp = identity, E = E)
save_response(res, "alpha_richness")

tr <- res$tr
p_loo <- map_dbl(seq_len(nrow(tr)), function(i)
  gam_fit(E$TM$dynamic, tr[-i, ], tr[i, , drop = FALSE], spatial = TRUE))
loo <- tibble(model = "gam_dynamic", taxon = "Richness", stn = tr$StationNme, DBOreg = tr$DBOreg,
              year = tr$DataYear, y = tr$resp, p = p_loo)
saveRDS(loo, "data/alpha_richness_train_loo.rds")
cat(sprintf("saved -> data/alpha_richness_train_loo.rds (%d training station-years)\n", nrow(loo)))
