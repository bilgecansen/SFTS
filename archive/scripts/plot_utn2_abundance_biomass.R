# Total abundance and total biomass at station UTN2 (DBO 3) through time.
#
# Raw scale, from the NOAA CLASS workbook columns TotAbd (individuals m-2) and TotGC (g C m-2).
# Every UTN2 sample in the workbook is used, 2000-2019, not only the 15-year analysis grid, so
# the 2010 onset of the abundance rise is visible. There was no July cruise in 2009, and UTN2
# has one grab per year, so no averaging is needed.
#
# Abundance peaks in 2011 and declines thereafter; biomass steps up from 2013 and peaks in 2015
# and 2017 -- the recruitment-then-growth sequence. It is specific to UTN2: across DBO 3 the
# stations that gained biomass did not gain abundance.
#
# Output: figures/utn2_abundance_biomass.{png,pdf}

suppressMessages({ library(tidyverse); library(readxl) })

x <- suppressWarnings(read_excel(
  "data/AllStation_BenthicInfauna_CLASS_ALL3_2000-2019_NOAA_abwk122023.xlsx")) %>%
  filter(StationNme == "UTN2")
stopifnot(!anyDuplicated(x$DataYear))

d <- x %>%
  transmute(year = DataYear, Abundance = TotAbd, Biomass = TotGC) %>%
  pivot_longer(-year, names_to = "measure") %>%
  complete(year = 2000:2019, measure)            # 2009 left as a gap in the line

LAB <- c(Abundance = "Abundance (individuals m-2)", Biomass = "Biomass (g C m-2)")

g <- ggplot(d, aes(year, value)) +
  geom_line(linewidth = 0.8, colour = "grey25", na.rm = TRUE) +
  geom_point(size = 2, colour = "grey15", na.rm = TRUE) +
  facet_wrap(vars(measure), ncol = 1, scales = "free_y", labeller = as_labeller(LAB)) +
  scale_x_continuous(breaks = seq(2000, 2019, 4)) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(x = NULL, y = NULL, title = "UTN2, total") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 10),
        strip.background = element_rect(fill = "grey95", colour = "grey80"))

ggsave("figures/utn2_abundance_biomass.png", g, width = 95, height = 115, units = "mm", dpi = 300)
ggsave("figures/utn2_abundance_biomass.pdf", g, width = 95, height = 115, units = "mm")
cat("saved -> figures/utn2_abundance_biomass.png\n")
