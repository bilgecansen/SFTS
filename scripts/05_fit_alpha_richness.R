# 05  Alpha richness
#
# Family richness -- the number of families with biomass > 0 in the station-year's grab, counted
# over all 226 families -- through the five models (rf_static, rf_dynamic, rf_svc, gam_static,
# gam_dynamic), trained on 2000-2012 and predicted for 2013-2019. NOT fourth-root transformed:
# the fourth root was chosen to fix biomass skew (17.6 -> 2.0), and richness is already
# near-symmetric (skew -0.24, 17-49 families), so it is modelled as the count itself.
#
# Input   data/dbo_richness.csv                richness per station-year
#         data/decomp_dbo_traintest.rds        from 01, via setup_env()
#         data/dbo_env.csv                     breakup, via setup_env()
# Output  data/alpha_richness_preds.rds        test-block predictions: station-year x model
#         data/alpha_richness_skill.rds        four-component skill per model
#         data/alpha_richness_shap_rf_dynamic.rds  TreeSHAP values of rf_dynamic, test block (figS4)
#
# Models, gates and skill are defined in scripts/functions.R.

source("scripts/functions.R")
E <- setup_env()

d <- rd("dbo_richness.csv") %>% mutate(taxon = "Richness")
res <- fit_response(d, rung = "richness", col = "richness", resp = identity, E = E)
save_response(res, "alpha_richness")
save_shap(shap_rf_dynamic(d, col = "richness", resp = identity, E = E), "alpha_richness")
