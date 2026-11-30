suppressMessages({library(rnpn); library(tidyverse)})
rs <- "bsen3@wisc.edu"
sp <- npn_species()
decid <- sp %>% filter(functional_type == "Deciduous broadleaf") %>% pull(species_id)
cat("deciduous broadleaf species:", length(decid), "\n")
d <- npn_download_site_phenometrics(
  request_source = rs, years = as.character(1999:2024),
  species_ids = decid, phenophase_ids = c(371, 373)
)
saveRDS(d, "data/npn_raw_leafout.rds")
cat("DONE rows:", nrow(d), "cols:", ncol(d), "\n")
print(names(d))
