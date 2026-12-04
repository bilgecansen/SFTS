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
#         data/dbo_env.csv                     ice breakup, via setup_env()
# Output  data/alpha_richness_preds.rds        test-block predictions: station-year x model
#         data/alpha_richness_skill.rds        skill per model and part, with the best model
#         data/alpha_richness_bias.rds         bias per model
#         data/alpha_richness_trajectories.rds observed and predicted trajectories per model (fig5)
#         data/alpha_richness_parts.rds        the four parts of every row, observed and predicted (fig2)
#         data/alpha_richness_shap_rf_dynamic.rds  TreeSHAP values of rf_dynamic, test block
#         data/alpha_richness_shap_attribution.rds rf_dynamic's skill split by variable (figS3)
#
# Models, inclusion criteria and skill are defined in scripts/functions.R.

source("scripts/functions.R")
E <- setup_env()

d <- rd("dbo_richness.csv") %>%
  mutate(taxon = "Richness")

res <- fit_response(
  d,
  rung = "richness",
  col = "richness",
  resp = identity,
  E = E
)

save_response(res, "alpha_richness")

save_result(parts_of_rows(res$preds), "alpha_richness", "parts")

save_result(
  trajectory_series(
    d,
    col = "richness",
    resp = identity,
    E = E,
    preds = res$preds
  ),
  "alpha_richness",
  "trajectories"
)

sh <- shap_rf_dynamic(d, col = "richness", resp = identity, E = E)
save_result(sh, "alpha_richness", "shap_rf_dynamic")
save_result(
  shap_attribution(sh, res$preds),
  "alpha_richness",
  "shap_attribution"
)
