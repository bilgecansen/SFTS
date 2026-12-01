# 02  Family biomass
#
# Fourth-root biomass of the 57 gated families, through the five models (rf_static, rf_dynamic,
# rf_svc, gam_static, gam_dynamic), trained on 2000-2012 and predicted for 2013-2019. Forests are
# fitted family by family; each GAM is fitted once across families with family-level smooths.
#
# Input   data/dbo_family.csv               families at their gated stations, zeros kept
#         data/decomp_dbo_traintest.rds     from 01, via setup_env()
#         data/dbo_env.csv                  breakup, via setup_env()
# Output  data/family_biomass_preds.rds     test-block predictions: family x station-year x model
#         data/family_biomass_skill.rds     four-component skill per model
#
# Models, gates and skill are defined in scripts/functions.R.

source("scripts/functions.R")
E <- setup_env()

d <- rd("dbo_family.csv") %>% rename(taxon = family)
res <- fit_response(d, rung = "family", col = "biomass", resp = fourth, E = E)
save_response(res, "family_biomass")
