# SFTS

R scripts and data for the manuscript titled "Spatio-temporal data do not bypass the space-time equivalence assumption in species distribution models".

The analysis uses benthic infauna from the Distributed Biological Observatory (DBO) in the northern Bering and Chukchi seas: 16 stations in three regions (DBO 1–3), sampled in 16 years (2000, 2001, 2003–2007 and 2011–2019), 242 station-years in all. Five species distribution models are trained on 2000–2012 and predict 2013–2019 for four responses: family, class and total biomass and family richness (alpha). Their prediction error is split into the abundance distribution and the global, regional and station trajectories.

## Data

Everything the analysis reads is in four CSV files in `data/`. They join on `StationNme` and `DataYear`.

| file | rows | contents |
|---|---|---|
| `dbo_env.csv` | 242 | one row per station-year: grab ID, station, year, region, position, depth, eleven environmental variables, sea ice breakup |
| `dbo_family.csv` | 9,901 | family biomass, long format: 57 families at the stations where each passes the prevalence filter |
| `dbo_class.csv` | 1,876 | class biomass, long format: 8 classes at the stations where each passes the prevalence filter, plus total biomass as class `Total` |
| `dbo_richness.csv` | 242 | family richness per station-year |

**`dbo_env.csv` columns.** Units follow the NOAA source workbooks.

| column | description |
|---|---|
| `uniqueID` | NOAA grab identifier |
| `StationNme`, `DataYear`, `DBOreg` | station, year and DBO region (1, 2, 3) |
| `Latitude`, `Longitude` | grab position |
| `Depth` | water depth (m) |
| `Temp`, `Salinity` | water temperature (°C) and salinity |
| `integchla`, `sedchla` | integrated water-column and sediment chlorophyll *a* |
| `Ammonia`, `Phosphate`, `NiTriTra`, `Silicate` | ammonium, phosphate, nitrite + nitrate and silicate |
| `phigte5` | percentage of sediment finer than 5 phi (mud) |
| `TOC`, `cn` | sediment total organic carbon and carbon:nitrogen ratio |
| `breakup` | day of year on which the winter's sea ice cover ended |

**Biomass** in `dbo_family.csv` and `dbo_class.csv` is in grams carbon, as in the NOAA workbooks, untransformed. Zeros are kept as observed absences. The analysis models the fourth root.

### How the data were prepared

The CSVs were built from the NOAA DBO benthic infauna and environmental workbooks and from the NSIDC Sea Ice Index daily sea ice concentration (G02135, 25 km grid), 1 September 1999 to 31 December 2019. The preparation code is not part of this repository.

- **Station-years.** The scripts use grabs from SWL cruises at DBO 1–3 stations. Stations DBO2.7, BCL6C and UTBS2A are excluded, as are the late-starting stations SEC2–SEC8 and the sparsely sampled years 2008 and 2010. Grabs missing any environmental variable are dropped, which removes 2002.
- **Families and classes.** A taxon is kept at a station if it had biomass in at least 5 years there. It is kept in the data if at least 5 stations remain. Of the ten NOAA class columns, the residual `Others` bin is excluded and Echinoidea fails the filter, leaving eight classes.
- **Total biomass** is the NOAA `TotGC` column, the sum of all ten class columns.
- **Family richness** is the number of families with biomass above zero in the grab, counted over all 226 families in the NOAA data, not only the 57 retained ones.
- **Breakup.** Daily concentration is extracted at each station. For a cruise in year *t*, the ice year runs from 1 September of *t* − 1 to 31 August of *t*. Breakup is the day of year after the last day of the longest continuous run of days at 15% concentration or more. Two station-years with no ice at all (SLIP1 and SLIP2 in 2018) take the station's 2000–2019 median.

## Pipeline

Run the scripts in order from the project root. Everything except the randomization test (07) takes about a minute; 07 takes about 37 minutes on 12 cores.

```bash
for f in scripts/0*_*.R; do Rscript "$f"; done
```

| script | does | writes |
|---|---|---|
| `01_wrangle_dbo_decomp_traintest.R` | splits the years into training (2000–2012, 131 station-years) and test (2013–2019, 111) and decomposes each environmental variable within each block into spatial, global, regional and residual parts | `data/decomp_dbo_traintest.rds` |
| `02_fit_family_biomass.R` | family biomass through the five models; skill in every part of the decomposition with the best model marked, and bias | `data/family_biomass_{preds,skill,bias}.rds` |
| `03_fit_class_biomass.R` | class biomass, as 02 | `data/class_biomass_{preds,skill,bias}.rds` |
| `04_fit_total_biomass.R` | total biomass, as 02; also the observed and predicted trajectories, and SHAP values of the dynamic random forest on the test years with its skill split by variable | `data/total_biomass_{preds,skill,bias,trajectories,shap_rf_dynamic,shap_attribution}.rds` |
| `05_fit_alpha_richness.R` | family richness, as 04; also the four parts of every test row, observed and predicted, for figure 2 | `data/alpha_richness_{preds,skill,bias,trajectories,parts,shap_rf_dynamic,shap_attribution}.rds` |
| `07_randomization_test.R` | tests every value in figure 3 against its winning model (read from the skill tables) refitted on training data with the response shuffled (1000 shuffles, all cores) | `data/randomization_test.rds` |
| `08_plot_figures.R` | draws figures 1–6 and supplementary figures S1–S3 from the saved tables; computes nothing | `figures/fig1`–`fig6`, `figures/figS1`–`figS3` (`.png`, `.pdf`) |
| `functions.R` | the models and every calculation behind the figures (skill, best model, bias, trajectories, SHAP attribution), shared by scripts 02–05 and 07; sourced, not run on its own | — |

`08_plot_figures.R` can draw a subset: `Rscript scripts/08_plot_figures.R 2 S1` draws figures 2 and S1.

### Models

The five models differ only in how the environment enters:

| model | trained on | predicts with |
|---|---|---|
| RF static | station means of the environment | each year's raw values in the same slots |
| RF dynamic | raw yearly values | raw yearly values |
| RF decomposed | spatial, global, regional and residual parts, plus breakup's three temporal parts | the same parts |
| GAM static | station means of the environment | each year's raw values in the same slots |
| GAM dynamic | raw yearly values, plus a smooth of position | raw yearly values |

- **Shared terms.** Every model includes depth, and the forests also include latitude and longitude.
- **Phosphate** is excluded from all models.
- **Fitting.** Forests are fitted taxon by taxon. Each GAM is fitted once across taxa, with taxon-level smooths.
- **Skill.** Skill on the test years is split into four parts: abundance distribution, global trajectory, regional trajectory and station trajectory.
- **Randomization test.** Each value in figure 3 is compared with the same model trained on data whose response has been shuffled among the training rows within each taxon, which breaks the link with the environment. The one-sided p value is the share of 1000 shuffles whose skill reaches the observed value.

### Figures

| figure | content |
|---|---|
| 1 | study area: stations and regions |
| 2 | decomposing prediction skill, step by step: how the observations are split into the abundance distribution and the global, regional and station trajectories, and how each part of the predictions is compared with the same part of the observations (family richness, GAM dynamic) |
| 3 | prediction skill by part of the decomposition, best model per cell; cells not significant in the randomization test are faded |
| 4 | abundance distribution, observed vs predicted (total biomass and family richness) |
| 5 | trajectories, best model per panel from figure 3: global trajectory of family richness, DBO 1 and DBO 2 regional trajectories of total biomass; observed in every year, predicted in the test years |
| 6 | total biomass: SHAP attribution of the dynamic random forest's prediction skill to each variable, in the abundance distribution and the global and regional trajectories, and of its bias |
| S1 | bias of each model, as a percentage of the observed mean (supplementary) |
| S2 | total biomass: prediction skill of all five models in every part of the decomposition; axis cut at −0.2 (supplementary) |
| S3 | family richness: as figure 6 (supplementary) |

## Requirements

R with the packages `tidyverse`, `ranger`, `mgcv`, `treeshap`, `sf`, `rnaturalearth`, `rnaturalearthdata` and `patchwork`.

## Other folders

- `docs/` holds the methods write-ups: decomposing prediction error (`prediction_decomposition.qmd`, rendered to PDF and Word), and how the SHAP attribution in figures 6 and S3 is calculated (`shap_attribution.qmd`, rendered to PDF and Word).
- `archive/` holds earlier exploratory analyses that are not part of this pipeline. Community turnover (beta richness, generalized dissimilarity models; the former figure 5) was archived on 2026-12-01: `archive/scripts/06_fit_beta_richness.R` fits it and `archive/scripts/plot_beta_richness.R` draws it, using the packages `gdm` and `vegan`.
