# 04  Total biomass
#
# Fourth-root total biomass through
# the five models (rf_static, rf_dynamic, rf_svc, gam_static, gam_dynamic),
# trained on 2000-2012 and predicted for 2013-2019.
#
# Input   data/dbo_class.csv                   the "Total" rows
#         data/decomp_dbo_traintest.rds        from 01, via setup_env()
#         data/dbo_env.csv                     ice breakup, via setup_env()
# Output  data/total_biomass_preds.rds         test-block predictions: station-year x model
#         data/total_biomass_skill.rds         skill per model and part, with the best model
#         data/total_biomass_bias.rds          bias per model
#         data/total_biomass_trajectories.rds  observed and predicted trajectories per model (fig5)
#         data/total_biomass_shap_rf_dynamic.rds   TreeSHAP values of rf_dynamic, test block
#         data/total_biomass_shap_attribution.rds  rf_dynamic's skill split by variable (fig6)
#
# Models, inclusion criteria and skill are defined in scripts/functions.R.

source("scripts/functions.R")
E <- setup_env()

d <- rd("dbo_class.csv") %>%
  filter(class == "Total") %>%
  rename(taxon = class)

res <- fit_response(d, rung = "total", col = "biomass", resp = fourth, E = E)

save_response(res, "total_biomass")

save_result(
  trajectory_series(
    d,
    col = "biomass",
    resp = fourth,
    E = E,
    preds = res$preds
  ),
  "total_biomass",
  "trajectories"
)

sh <- shap_rf_dynamic(d, col = "biomass", resp = fourth, E = E)
save_result(sh, "total_biomass", "shap_rf_dynamic")
save_result(
  shap_attribution(sh, res$preds),
  "total_biomass",
  "shap_attribution"
)
