# RF BBS SITE-LEVEL figures (SI robustness companion to the strata-level RF
# figures). The population unit is the individual BBS route (site) rather than
# the state x BCR stratum -- no averaging of sites within a stratum. Same
# median-band style and treatments; three models each (static/dynamic/decomposed).
#   Temporal        - train < 2011, same routes, future years
#   Buffered        - train < 2001, 2001-2010 dropped, future years
#   Spatiotemporal  - spatial block CV (K=8), unseen routes
# Only treatments whose results file exists are plotted (the spatiotemporal CV is
# run separately and may not be present yet).

source("scripts/plot_helpers.R")

mlv <- c("Static", "Dynamic", "Decomposed")

plot_if <- function(path, stem, title) {
  if (file.exists(path)) make_medband(path, stem, title, mlv, 165)
  else cat(sprintf("skip (missing): %s\n", path))
}

plot_if("data/rf_bbs_site_results.rds", "rf_bbs_site_temporal",
  "RF site-level — Temporal (train < 2011)")
plot_if("data/rf_bbs_site_buffer_results.rds", "rf_bbs_site_buffered",
  "RF site-level — Buffered (train < 2001, 2001-2010 dropped)")
plot_if("data/rf_bbs_site_spatialcv_k8_results.rds", "rf_bbs_site_spatiotemporal",
  "RF site-level — Spatiotemporal block CV (K=8)")
