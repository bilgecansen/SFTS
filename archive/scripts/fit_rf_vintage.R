# One decomposition per model vintage: does accumulating data make each component more
# predictable, and which ones?
#
# WHY THIS EXISTS. The rolling-origin comparison in fit_rf_rolling.R stitches together seven
# models -- one prediction per year, each from a different fit -- and then decomposes the
# stitched series. That series is not any model's claim. The abundance distribution in
# particular is a TIME-INVARIANT quantity taken as a station mean across predictions that
# seven different models made, a spatial pattern none of them asserted. Model vintage is also
# nearly collinear with forecast year there, so anything the models learn monotonically enters
# the year effect as a ramp.
#
# Here each vintage is scored as its own coherent object instead. Vintage t is fitted on every
# year before t and then predicts ALL 111 test rows, so it produces one complete set of
# predictions over the block and one valid four-way decomposition. Seven vintages, seven
# decompositions, read as a sequence.
#
# IN-SAMPLE ROWS. Vintage 2019 has trained on 2013-2018, so predicting those rows ordinarily
# would score its own training data. Rows a vintage has seen therefore get OUT-OF-BAG
# predictions -- each tree predicts only the rows it did not draw -- and rows it has not seen
# get ordinary predictions. Same convention as plot_dyn_trajectory.R across the block boundary.
# Vintage 2013 has seen no test rows at all, so it reduces exactly to the fixed model, which is
# asserted below.
#
# What the sequence CANNOT settle: a later vintage is better informed AND is scoring more of
# the block out-of-bag rather than out-of-sample. Out-of-bag is the weaker standard, so a rising
# line is an upper bound on the gain from data, not a clean estimate of it.
#
# Output: figures/dyn_vintage.{png,pdf}, data/dyn_vintage.rds

suppressMessages({ library(tidyverse); library(ranger) })

set.seed(1)
NTREE <- 2000
base <- c("Temp","Salinity","integchla","sedchla","Ammonia","Phosphate",
          "NiTriTra","Silicate","phigte5","TOC","cn")
TERMS <- c("Depth", base)
FRM <- as.formula(paste("y ~", paste(TERMS, collapse = " + ")))
CMP <- c("Abundance distribution", "Global trajectory",
         "Regional trajectory", "Station trajectory")
COLR <- c("#4E79A7", "#DD9100", "#59A14F", "#B07AA1") %>% set_names(CMP)

env <- readRDS("data/decomp_dbo_traintest.rds") %>% select(-DBOreg)
tot <- readRDS("data/dbo_resp_total.rds")
d <- inner_join(tot, env, by = c("StationNme", "DataYear")) %>%
  transmute(stn = StationNme, reg = as.integer(as.character(DBOreg)), year = DataYear, set,
            y = biomass^0.25, across(all_of(TERMS))) %>%
  mutate(ry = paste(reg, year))
stopifnot(nrow(d) == nrow(tot), !anyNA(d))

tr <- filter(d, set == "train"); te <- filter(d, set == "test")
YRS <- sort(unique(te$year))

# ---- four components, computed over the whole test block ---------------------------------
comps <- function(v) {
  f1 <- fitted(lm(v ~ factor(te$stn)))
  f2 <- fitted(lm(v ~ factor(te$stn) + factor(te$year)))
  f3 <- fitted(lm(v ~ factor(te$stn) + factor(te$year) + factor(te$ry)))
  list(as.numeric(f1 - mean(v)), as.numeric(f2 - f1),
       as.numeric(f3 - f2), as.numeric(v - f3)) %>% set_names(CMP)
}
A <- comps(te$y)
skill <- function(p) { E <- comps(p); map2_dbl(A, E, ~ 1 - sum((.x - .y)^2) / sum(.x^2)) }

# ---- one fit per vintage; seen rows out-of-bag, unseen rows predicted --------------------
vintage <- function(t) {
  trn <- filter(d, year < t)
  m <- ranger(FRM, data = trn, num.trees = NTREE, seed = 1, num.threads = 0)
  oob <- tibble(stn = trn$stn, year = trn$year, p = m$predictions)
  uns <- filter(te, year >= t)
  got <- bind_rows(inner_join(select(te, stn, year), oob, by = c("stn", "year")),
                   tibble(stn = uns$stn, year = uns$year,
                          p = as.numeric(predict(m, data = as.data.frame(uns))$predictions)))
  out <- select(te, stn, year) %>% left_join(got, by = c("stn", "year"))
  stopifnot(nrow(out) == nrow(te), !anyNA(out$p))
  list(p = out$p, n_train = nrow(trn), n_years = n_distinct(trn$year),
       n_seen = sum(te$year < t))
}

V <- map(YRS, vintage) %>% set_names(YRS)
p_fixed <- as.numeric(predict(ranger(FRM, data = tr, num.trees = NTREE, seed = 1,
                                     num.threads = 0),
                              data = as.data.frame(te))$predictions)
# vintage 2013 trains on exactly the fixed training set and has seen no test row
stopifnot(max(abs(V[[1]]$p - p_fixed)) < 1e-12)
cat("check: vintage 2013 reduces exactly to the fixed model\n\n")

res <- imap_dfr(V, function(v, t) tibble(vintage = as.integer(t), n_train = v$n_train,
  n_years = v$n_years, test_rows_seen = v$n_seen,
  component = CMP, skill = skill(v$p))) %>%
  mutate(component = factor(component, CMP))
fixed <- tibble(component = factor(CMP, CMP), skill = skill(p_fixed))
saveRDS(list(vintage = res, fixed = fixed), "data/dyn_vintage.rds")

# ---- figure --------------------------------------------------------------------------------
g <- ggplot(res, aes(vintage, skill, colour = component)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.4) +
  geom_hline(data = fixed, aes(yintercept = skill, colour = component),
             linetype = "22", linewidth = 0.5, show.legend = FALSE) +
  geom_line(linewidth = 0.9) + geom_point(size = 2.1) +
  facet_wrap(~ component, nrow = 2, scales = "free_y") +
  scale_colour_manual(values = COLR, guide = "none") +
  scale_x_continuous(breaks = YRS) +
  labs(x = "Model vintage (fitted on every year before this one)", y = "Skill on the test block",
       title = "One decomposition per vintage, dynamic model, total biomass",
       subtitle = "dashed = the fixed model (2001-2012); rows a vintage has seen are scored out-of-bag") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 10),
        plot.subtitle = element_text(size = 8.5, colour = "grey30"),
        strip.background = element_rect(fill = "grey95", colour = "grey80"))

ggsave("figures/dyn_vintage.png", g, width = 190, height = 140, units = "mm", dpi = 300)
ggsave("figures/dyn_vintage.pdf", g, width = 190, height = 140, units = "mm")
cat("saved -> figures/dyn_vintage.png\n\n")

cat("=== skill by vintage (each vintage predicts all 111 test rows) ===\n")
print(as.data.frame(res %>%
  select(vintage, n_train, test_rows_seen, component, skill) %>%
  pivot_wider(names_from = component, values_from = skill) %>%
  mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
cat("\nfixed model for reference:\n")
print(as.data.frame(fixed %>% mutate(skill = round(skill, 3))), row.names = FALSE)
