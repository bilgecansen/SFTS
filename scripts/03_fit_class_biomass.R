# 03  Class biomass
#
# Fourth-root biomass of the 7 classes (of 8 in data/dbo_class.csv) that meet the inclusion
# criteria, through the five models (rf_static, rf_dynamic, rf_svc, gam_static, gam_dynamic),
# trained on 2000-2012 and predicted for 2013-2019. 6 of the 7 have enough residual degrees of
# freedom to be scored (skill_of). Forests are fitted class by class; each GAM is fitted once
# across classes with class-level smooths.
#
# Input   data/dbo_class.csv                each class at the stations where it meets the
#                                           inclusion criteria (the "Total" rows are total
#                                           biomass, script 04)
#         data/decomp_dbo_traintest.rds     from 01, via setup_env()
#         data/dbo_env.csv                  ice breakup, via setup_env()
# Output  data/class_biomass_preds.rds      test-block predictions: class x station-year x model
#         data/class_biomass_skill.rds      skill per model and part, with the best model
#         data/class_biomass_bias.rds       bias per model
#
# Models, inclusion criteria and skill are defined in scripts/functions.R.

source("scripts/functions.R")
E <- setup_env()

d <- rd("dbo_class.csv") %>%
  filter(class != "Total") %>%
  rename(taxon = class)

# mgcv warns "repeated 1-d smooths of same variable" because each covariate has a shared smooth
# and a per-taxon "fs" smooth. This is expected. The penalties keep the two apart
# (model GS in Pedersen et al. 2019, PeerJ 7:e6876).
res <- fit_response(d, rung = "class", col = "biomass", resp = fourth, E = E)

save_response(res, "class_biomass")
