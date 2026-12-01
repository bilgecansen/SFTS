# 04  Total biomass
#
# Fourth-root total biomass (the NOAA workbook's TotGC, the sum of all ten class columns) through
# the five models (rf_static, rf_dynamic, rf_svc, gam_static, gam_dynamic), trained on 2000-2012
# and predicted for 2013-2019.
#
# Input   data/dbo_class.csv                   the "Total" rows
#         data/decomp_dbo_traintest.rds        from 01, via setup_env()
#         data/dbo_env.csv                     breakup, via setup_env()
# Output  data/total_biomass_preds.rds         test-block predictions: station-year x model
#         data/total_biomass_skill.rds         four-component skill per model
#         data/total_biomass_shap_rf_dynamic.rds   TreeSHAP values of rf_dynamic, test block (figS3)
#
# Models, gates and skill are defined in scripts/functions.R.

source("scripts/functions.R")
E <- setup_env()

d <- rd("dbo_class.csv") %>% filter(class == "Total") %>% rename(taxon = class)
res <- fit_response(d, rung = "total", col = "biomass", resp = fourth, E = E)
save_response(res, "total_biomass")
save_shap(shap_rf_dynamic(d, col = "biomass", resp = fourth, E = E), "total_biomass")
