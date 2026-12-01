# Train/test decomposition of the DBO environment, each block decomposed within its
# own years so nothing crosses the boundary.
#
# SPLIT AT 2012/2013. The 16 sampled years are 2000, 2001, 2003-2007 and 2011-2019:
#     train  2000, 2001, 2003-2007, 2011, 2012   (9 years, 131 station-years)
#     test   2013-2019                           (7 years, 111 station-years)
# Test years begin immediately after the last training year, so prediction lead time is
# 1-7 years.
#
# FOUR COMPONENTS, by sequential orthogonal projection within each block:
#     station  ->  year  ->  region:year  ->  residual
#   -> _spatial / _global / _regional / _residual, summing exactly to the
# block-centered value. Same term order as the four-component error decomposition in
# scripts/functions.R (skill_of). Station is nested in region, so station is entered first and the
# time-invariant latitudinal gradient lands in _spatial.
#
# RAW env is additionally centered by the TRAIN grand mean, so the static model's
# test projection (raw values fed into the _spatial slots) is on the train-centered
# scale.
#
# Input: data/dbo_env.csv, one row per station-year, environment raw and uncentred.
#
# Output -> data/decomp_dbo_traintest.rds
#   StationNme, DataYear, DBOreg, set, Depth, Latitude, Longitude,
#   raw base, base_spatial / _global / _regional / _residual
library(tidyverse)

CUT <- 2012                        # last training year

base <- c("Temp","Salinity","integchla","sedchla","Ammonia","Phosphate",
          "NiTriTra","Silicate","phigte5","TOC","cn")

env <- read_csv("data/dbo_env.csv", show_col_types = FALSE) %>%
  mutate(DBOreg = as.character(DBOreg)) %>%
  select(StationNme, DataYear, DBOreg, Depth, Latitude, Longitude, all_of(base))
stopifnot(!anyDuplicated(env[c("StationNme", "DataYear")]), !anyNA(env))

yrs <- sort(unique(env$DataYear))
train_yrs <- yrs[yrs <= CUT]
test_yrs  <- yrs[yrs > CUT]

decompose_block <- function(x) {
  stn <- factor(x$StationNme)
  yr  <- factor(x$DataYear)
  ry  <- factor(paste(x$DBOreg, x$DataYear))
  out <- x
  for (v in base) {
    cx <- x[[v]] - mean(x[[v]], na.rm = TRUE)
    f1 <- fitted(lm(cx ~ stn, na.action = na.exclude))
    f2 <- fitted(lm(cx ~ stn + yr, na.action = na.exclude))
    f3 <- fitted(lm(cx ~ stn + yr + ry, na.action = na.exclude))
    out[[paste0(v, "_spatial")]]  <- as.numeric(f1)
    out[[paste0(v, "_global")]]   <- as.numeric(f2 - f1)
    out[[paste0(v, "_regional")]] <- as.numeric(f3 - f2)
    out[[paste0(v, "_residual")]] <- as.numeric(cx - f3)
  }
  out
}

tr <- decompose_block(filter(env, DataYear %in% train_yrs)) %>% mutate(set = "train")
te <- decompose_block(filter(env, DataYear %in% test_yrs))  %>% mutate(set = "test")

g <- env %>% filter(DataYear %in% train_yrs) %>%
  summarise(across(all_of(base), ~ mean(.x, na.rm = TRUE)))
for (v in base) { tr[[v]] <- tr[[v]] - g[[v]]; te[[v]] <- te[[v]] - g[[v]] }

out <- bind_rows(tr, te)

# ROUNDED TO 10 DECIMALS. lm() returns fitted values with arithmetic noise in the last digits,
# so the rows of one station do not carry one identical _spatial value: the training block held
# 59-82 distinct values per _spatial column instead of 16. The forests split between these
# near-copies and the static GAM builds its spline basis on them, so results depended on the
# noise -- the same data computed in a different row order gave different skill. Rounding
# restores one value per station (16 per block) and makes the results independent of how the
# numbers were computed. The data carry at most 8 decimals, so nothing real is lost.
num <- setdiff(names(out)[sapply(out, is.numeric)], "DataYear")
out <- mutate(out, across(all_of(num), ~ round(.x, 10)))
stopifnot(all(out %>% group_by(set) %>%
                summarise(across(ends_with("_spatial"), n_distinct)) %>%
                select(-set) == n_distinct(out$StationNme)))

saveRDS(out, "data/decomp_dbo_traintest.rds")

cat(sprintf("train %d years (%s): %d station-years\n", length(train_yrs),
            paste(range(train_yrs), collapse = "-"), nrow(tr)))
cat(sprintf("test  %d years (%s): %d station-years\n", length(test_yrs),
            paste(range(test_yrs), collapse = "-"), nrow(te)))
cat(sprintf("max additivity error: %.1e\n",
    max(map_dbl(base, function(v) {
      s <- out[[paste0(v,"_spatial")]] + out[[paste0(v,"_global")]] +
           out[[paste0(v,"_regional")]] + out[[paste0(v,"_residual")]]
      cx <- ave(out[[v]], out$set, FUN = function(z) z - mean(z))
      max(abs(cx - s))
    }))))
cat("saved -> data/decomp_dbo_traintest.rds\n")
