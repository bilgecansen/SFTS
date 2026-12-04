# 02  Family biomass
#
# Fourth-root biomass of the 29 families (of 57 in data/dbo_family.csv) that meet the inclusion
# criteria, through the five models (rf_static, rf_dynamic, rf_svc, gam_static, gam_dynamic),
# trained on 2000-2012 and predicted for 2013-2019. Forests are fitted family by family; each GAM
# is fitted once across families with family-level smooths.
#
# Input   data/dbo_family.csv               each family at the stations where it meets the
#                                           inclusion criteria, zeros kept
#         data/decomp_dbo_traintest.rds     from 01, via setup_env()
#         data/dbo_env.csv                  ice breakup, via setup_env()
# Output  data/family_biomass_preds.rds     test-block predictions: family x station-year x model
#         data/family_biomass_skill.rds     skill per model and part, with the best model
#         data/family_biomass_bias.rds      bias per model
#
# Models, inclusion criteria and skill are defined in scripts/functions.R.

source("scripts/functions.R")
E <- setup_env()

d <- rd("dbo_family.csv") %>%
  rename(taxon = family)

# mgcv warns "repeated 1-d smooths of same variable" because each covariate has a shared smooth
# and a per-taxon "fs" smooth. This is expected. The penalties keep the two apart
# (model GS in Pedersen et al. 2019, PeerJ 7:e6876).
res <- fit_response(d, rung = "family", col = "biomass", resp = fourth, E = E)

save_response(res, "family_biomass")
