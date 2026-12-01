# 04  Total biomass
#
# Fourth-root total biomass (the NOAA workbook's TotGC, the sum of all ten class columns) through
# the five models (rf_static, rf_dynamic, rf_svc, gam_static, gam_dynamic), trained on 2000-2012
# and predicted for 2013-2019.
#
# Also saves predictions for the TRAINING years from every model, which fig4 draws for 2000-2012
# in whichever panel that model wins in fig2:
#   forests   out of bag: each training row is predicted only by the trees whose bootstrap sample
#             left it out (the same forests as the test-block predictions)
#   GAMs      leave one out: each training row is predicted by the GAM fitted to the other 130
#             rows, with the same settings as the main fit
# Both static models predict with that year's raw values placed into the _spatial slots, as the
# static model always does.
#
# Input   data/dbo_class.csv                   the "Total" rows
#         data/decomp_dbo_traintest.rds        from 01, via setup_env()
#         data/dbo_env.csv                     breakup, via setup_env()
# Output  data/total_biomass_preds.rds         test-block predictions: station-year x model
#         data/total_biomass_skill.rds         four-component skill per model
#         data/total_biomass_train_preds.rds   training-year predictions, all five models
#
# Models, gates and skill are defined in scripts/functions.R.

source("scripts/functions.R")
E <- setup_env()

d <- rd("dbo_class.csv") %>% filter(class == "Total") %>% rename(taxon = class)
res <- fit_response(d, rung = "total", col = "biomass", resp = fourth, E = E, oob = TRUE)
save_response(res, "total_biomass")

# leave-one-out for the two GAMs
tr <- res$tr; TM <- E$TM
loo <- function(mod) map_dbl(seq_len(nrow(tr)), function(i) switch(mod,
  gam_static  = gam_fit(TM$static,  tr[-i, ], as_static(tr[i, , drop = FALSE], TM)),
  gam_dynamic = gam_fit(TM$dynamic, tr[-i, ], tr[i, , drop = FALSE], spatial = TRUE)))
gam_tr <- map_dfr(c("gam_static", "gam_dynamic"), function(mod)
  tibble(model = mod, taxon = "Total", stn = tr$StationNme, DBOreg = tr$DBOreg, year = tr$DataYear,
         y = tr$resp, p = loo(mod)))

train_preds <- bind_rows(res$train_oob, gam_tr)
stopifnot(nrow(train_preds) == 5 * nrow(tr), setequal(unique(train_preds$model), MODELS))
saveRDS(train_preds, "data/total_biomass_train_preds.rds")
cat(sprintf("saved -> data/total_biomass_train_preds.rds (%d rows: %d training station-years x 5 models)\n",
            nrow(train_preds), nrow(tr)))
