# RF BBS main-text figures (median-band style), one per treatment:
#   Temporal        - train < 2011, same populations, future years
#   Buffered        - train < 2001, 2001-2010 dropped, future years
#   Spatiotemporal  - spatial block CV (K=8), unseen populations, future years
# Three models each (static / dynamic / decomposed; RF has no SVC analog).

source("scripts/plot_helpers.R")

mlv <- c("Static", "Dynamic", "Decomposed")
make_medband("data/rf_bbs_results.rds", "rf_bbs_temporal",
  "RF — Temporal (train < 2011)", mlv, 165)
make_medband("data/rf_bbs_buffer_results.rds", "rf_bbs_buffered",
  "RF — Buffered (train < 2001, 2001-2010 dropped)", mlv, 165)
make_medband("data/rf_bbs_spatialcv_k8_results.rds", "rf_bbs_spatiotemporal",
  "RF — Spatiotemporal block CV (K=8)", mlv, 165)
