suppressMessages(library(tidyverse))
res <- readRDS("data/edf_diagnostic.rds")
mods <- c("static","dynamic","decomp","svc")

cat("=== edf/n ratio TAIL (overfitting yardstick) ===\n")
cat(sprintf("%-10s %8s %8s %8s %8s %8s\n","model","median","90%","95%","99%","max"))
for (m in mods) { d <- filter(res, model==m)$ratio
  cat(sprintf("%-10s %8.2f %8.2f %8.2f %8.2f %8.2f\n", m,
    median(d), quantile(d,.9), quantile(d,.95), quantile(d,.99), max(d))) }

cat("\nshare of species with edf/n > 0.5 / > 0.33 / > 0.25:\n")
for (m in mods) { d <- filter(res, model==m)$ratio
  cat(sprintf("  %-10s %.3f  %.3f  %.3f\n", m, mean(d>0.5), mean(d>0.33), mean(d>0.25))) }

# does the ratio blow up at small n?  worst 6 species by svc ratio
cat("\n=== worst 6 species by svc edf/n ratio (thin-sample cases) ===\n")
worst <- res %>% filter(model=="svc") %>% arrange(desc(ratio)) %>% head(6) %>%
  select(species_id, n, n_strata, total_edf, re_edf, ratio)
print(worst, n=6)

cat("\n=== worst 6 species by DECOMP edf/n ratio ===\n")
worstd <- res %>% filter(model=="decomp") %>% arrange(desc(ratio)) %>% head(6) %>%
  select(species_id, n, n_strata, total_edf, ratio)
print(worstd, n=6)

# saturation vs n: is k binding for data-RICH species (opposite of overfit)?
cat("\n=== spline saturation vs sample size (decomp model) ===\n")
d <- filter(res, model=="decomp") %>% mutate(nbin = cut(n, c(0,150,500,1500,Inf),
  labels=c("<150","150-500","500-1500",">1500")))
d %>% group_by(nbin) %>% summarise(n_species=n(), med_max_sat=median(max_sat),
  med_n_sat=median(n_sat), .groups="drop") %>% print()
cat("\n(max_sat ~1 => climate smooth using its full k=10 budget => k mildly BINDING, i.e. under-flexible, the opposite of overfitting)\n")
