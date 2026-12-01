# 03  Class biomass
#
# Fourth-root biomass of the 8 gated classes, through the five models (rf_static, rf_dynamic,
# rf_svc, gam_static, gam_dynamic), trained on 2000-2012 and predicted for 2013-2019. Forests are
# fitted class by class; each GAM is fitted once across classes with class-level smooths.
#
# Input   data/dbo_class.csv                classes at their gated stations (the "Total" rows
#                                           are total biomass, script 04)
#         data/decomp_dbo_traintest.rds     from 01, via setup_env()
#         data/dbo_env.csv                  breakup, via setup_env()
# Output  data/class_biomass_preds.rds      test-block predictions: class x station-year x model
#         data/class_biomass_skill.rds      four-component skill per model
#
# Models, gates and skill are defined in scripts/functions.R.

source("scripts/functions.R")
E <- setup_env()

d <- rd("dbo_class.csv") %>% filter(class != "Total") %>% rename(taxon = class)
res <- fit_response(d, rung = "class", col = "biomass", resp = fourth, E = E)
save_response(res, "class_biomass")
