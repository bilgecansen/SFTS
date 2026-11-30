# GAM BBS main-text figures (median-band style), one per treatment:
#   Temporal        - train < 2011, same populations, future years
#   Buffered        - train < 2001, 2001-2010 dropped, future years
#   Spatiotemporal  - spatial block CV (K=8), unseen populations, future years
# Four models each (static [2 vars] / dynamic / decomposed / svc). For the
# Spatiotemporal treatment SVC's per-population random effects are zeroed for
# unseen populations (see fit_gam_bbs_spatialcv.R).

source("scripts/plot_helpers.R")

mlv <- c("Static", "Dynamic", "Decomposed", "SVC")
make_medband("data/gam_bbs_results.rds", "gam_bbs_temporal",
  "GAM — Temporal (train < 2011)", mlv, 180)
make_medband("data/gam_bbs_buffer_results.rds", "gam_bbs_buffered",
  "GAM — Buffered (train < 2001, 2001-2010 dropped)", mlv, 180)
make_medband("data/gam_bbs_spatialcv_k8_results.rds", "gam_bbs_spatiotemporal",
  "GAM — Spatiotemporal block CV (K=8)", mlv, 180)
