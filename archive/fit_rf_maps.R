library(tidyverse)
library(ranger)
library(foreach)
library(patchwork)

theme_set(theme_bw())

maps <- readRDS("data/data_maps.rds")

species <- unique(maps$sci_name)

# RF models ---------------------------------------------------------------

# aggregate to strata and decompose data for RF
data_rf <- foreach(i = 1:length(species)) %do%
  {
    z <- filter(maps, sci_name == species[i]) %>%
      mutate(fec = njuv / nad)

    z <- z[!is.infinite(z$fec), ]
    z <- z[!is.na(z$bio1), ]
  }
names(data_rf) <- species

pb <- txtProgressBar(max = length(data_rf), style = 3)
var_imp <- list()
R2 <- c()

# All variables
for (i in 1:length(data_rf)) {
  res_rf <- ranger(
    log(fec) ~ .,
    data = select(
      data_rf[[i]],
      fec,
      elevs,
      year,
      lat,
      long,
      prop_hours,
      contains(c("spatial", "temporal", "residual")),
      -contains("lag_spatial"),
      site_id,
      -year
    ),
    num.trees = 2000,
    importance = "permutation"
  )

  R2[i] <- res_rf$r.squared
  var_imp[[i]] <- res_rf$variable.importance

  setTxtProgressBar(pb, i)
}

hist(R2)
var_imp_sel <- var_imp[which(R2 >= 0.25)]

med_imp <- foreach(i = 1:length(var_imp_sel), .combine = "rbind") %do%
  {
    z <- var_imp_sel[[i]][order(var_imp_sel[[i]], decreasing = T)]

    data.frame(
      best_imp = c(
        min(str_which(names(z), "spatial")),
        min(str_which(names(z), "temporal")),
        min(str_which(names(z), "residual"))
      ),
      #median(str_which(names(z), "party_hours"))),
      type = c("Spatial", "Temporal", "Residual")
    ) #, "elevs",
    #"lat", "lon", "party_hours"))
  }

ggplot() +
  geom_jitter(
    data = med_imp,
    aes(x = type, y = best_imp, color = type),
    alpha = 0.5
  ) +
  scale_color_manual(
    values = c(
      "Residual" = "#2A3132",
      "Spatial" = "#763626",
      "Temporal" = "#90AFC5"
    )
  ) +
  labs(y = "Rank of Top Variable", x = "Variable Composition Type") +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.border = element_blank(),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title = element_text(size = 10)
  )

# Cross-validation with space only models ---------------------------------

data_rf_sp <- map(
  data_rf,
  function(x)
    select(
      x,
      fec,
      elevs,
      year,
      site_id,
      #lat,
      #long,
      prop_hours,
      contains(c("spatial")),
      -contains("lag")
    )
)

#data_rf_sp <- data_rf_sp[which(R2_fam >= 0.25)]
data_rf_test <- data_rf

# Predictions with SFTS
data_pred_r <- foreach(i = 1:length(species)) %do%
  {
    years <- unique(data_rf_sp[[i]]$year)

    foreach(t = 1:length(years), .combine = "rbind") %do%
      {
        dat_train <- filter(data_rf_sp[[i]], year != years[t]) %>%
          select(-site_id, -year)

        dat_test <- filter(data_rf_test[[i]], year == years[t]) %>%
          select(
            fec,
            elevs,
            prop_hours,
            contains("bio"),
            -contains(c("spatial", "temporal", "residual", "lag")),
            site_id,
            year
          ) %>%
          select(-contains("lag")) %>%
          rename_with(~ paste(., "spatial", sep = "_"), contains("bio")) %>%
          as.data.frame()

        res_rf_sp <- ranger(
          log(fec) ~ .,
          data = dat_train,
          num.trees = 2000
        )

        y_pred <- predict(
          res_rf_sp,
          data = select(dat_test, -site_id, -year)
        )

        y_pred <- ((y_pred$predictions) -
          min(log(dat_train$fec))) /
          (max(log(dat_train$fec)) -
            min(log(dat_train$fec)))

        y <- ((log(dat_test$fec)) -
          min(log(dat_train$fec))) /
          (max(log(dat_train$fec)) -
            min(log(dat_train$fec)))

        data.frame(
          y_pred = y_pred,
          y = y,
          species_id = species[i],
          site = dat_test$site_id,
          year = dat_test$year
        )
      }
  }

pred_r <- map_dbl(data_pred_r, function(x) cor(x$y_pred, x$y))
idx_pred <- which(pred_r > 0.5)
data_pred_r <- data_pred_r[idx_pred]
pred_r <- pred_r[idx_pred]
species_sp_sel <- species[idx_pred]

plot_pred <- function(i) {
  ggplot(data_pred_r[[i]]) +
    geom_point(
      aes(
        x = y_pred,
        y = y,
        group = site
      ),
      color = "#763626",
      ,
      alpha = 0.5,
      size = 2
    ) +
    geom_line(
      aes(
        x = y_pred,
        y = y,
        group = site
      ),
      linewidth = 1.25,
      color = "#90AFC5",
      alpha = 0.75,
      se = F,
      method = "lm",
      stat = "smooth"
    ) +
    #scale_y_continuous(limits = c(0, 1)) +
    #scale_x_continuous(limits = c(0, 1)) +
    labs(
      title = species[i],
      y = "Observed Fecundity",
      x = "Predicted Fecundity"
    ) +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      axis.title.x = element_text(margin = margin(t = 10)),
      axis.title.y = element_text(margin = margin(r = 10)),
      axis.title = element_text(size = 10),
      plot.title = element_text(hjust = 0.5)
    )
}

order(pred_r, decreasing = T)

for (i in 1:length(pred_r)) print(plot_pred(i))

#plot_pred(11)
g2 <- plot_pred(25)
g3 <- plot_pred(18)
#plot_pred(13)

# Correlation comparison
data_pred_r2 <- do.call(rbind, data_pred_r)
data_pred_r2$gr <- paste(
  data_pred_r2$species_id,
  data_pred_r2$site,
  sep = "-"
)

cor_temp <- data_pred_r2 %>%
  group_by(species_id, site) %>%
  summarise(r = cor(y, y_pred)) %>%
  ungroup() %>%
  group_by(species_id) %>%
  summarise(r = median(r[!is.na(r)]))

cor_all <- data_pred_r2 %>%
  group_by(species_id) %>%
  summarise(r = cor(y, y_pred))

dat_cor <- data.frame(
  r = c(cor_all$r, cor_temp$r),
  type = rep(
    c("Spatio-temporal", "Temporal"),
    each = length(cor_all$r)
  )
)

ggplot(dat_cor) +
  geom_jitter(
    aes(x = type, y = r, color = type),
    alpha = 0.9,
    size = 2
  ) +
  scale_color_manual(
    values = c(
      "Spatio-temporal" = "#763626",
      "Temporal" = "#90AFC5"
    )
  ) +
  labs(y = "Prediction Correlation", x = "Prediction Type") +
  theme(
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    #axis.title.x = element_text(margin = margin(t = 10)),
    #axis.title.y = element_text(margin = margin(r = 10)),
    axis.title = element_text(size = 10)
  )
