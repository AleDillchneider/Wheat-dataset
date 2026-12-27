# LOEO Analisys
# Biomas vs index relation



# SETUP -------------------------------------------------------------------

library(readxl)
library(data.table)

library(ggplot2)
library(ggpmisc)
library(grid)
library(gridExtra)
library(egg)
library(extrafont)

library(lme4)
# library(pbkrtest)
library(nlme)
library(emmeans)
library(parallel)

theme_set(theme_bw())
zmargin <- theme(panel.spacing = unit(0, "lines"))

setwd("E:/Trigo analisis imagenes/")


# DATA IMPORTATION --------------------------------------------------------

data <- read_xlsx("data/BT_completo.xlsx", col_names = T, na = "")
str(data)
setDT(data)

setnames(data, "repeticion", "rep")

cols_factor <- c("ensayo", "tratamiento", "rep", "moment", "vuelo")
data[, (cols_factor) := lapply(.SD, as.factor), .SDcols = cols_factor]

# Mean table (ensayo-treatment-flight combinations)

cols_num <- c("BT", "doy", "date", "dds", "ndvi", "gcvi", "ndre", "gndvi", "CI")

data_mean <- data[, lapply(.SD, mean, na.rm = T),
                  by = .(ensayo, tratamiento, vuelo),
                  .SDcols = cols_num]


# DATA ANALYSES -----------------------------------------------------------

## Analysis at experiment level accounting for hierarchical levels ---

data$ensayo_vuelo <- paste(data$ensayo, data$vuelo, sep = "_")


## Leave-One-Experiment-Out Cross-Validation ####

index_vars <- c("ndvi", "gcvi", "ndre", "gndvi",  "CI")
trials <- unique(data_mean$ensayo)
mean_bt_obs <- mean(data_mean$BT, na.rm = T)

nrow(data_mean)                                   # n total → va en 2.3
data_mean[, .N, by = ensayo]                      # n por ensayo
data_mean[, .N, by = .(ensayo, vuelo, tratamiento)][N > 1]  # debería dar 0 filas

loeo_cv_results <- rbindlist(lapply(index_vars, function(idx) {
  
  # Collect out-of-sample predictions across all folds (experiments)
  fold_predictions <- rbindlist(lapply(trials, function(tr) {
    
    # Split training and testing datasets
    train_data <- data_mean[ensayo != tr]
    test_data <- data_mean[ensayo == tr]
    
    # Assign index column
    train_data$x <- train_data[[idx]]
    test_data$x <- test_data[[idx]]
    
    # Model fitting on training fold
    fit_lin <- lm(BT ~ x, data = train_data)
    fit_poly <- lm(BT ~ x + I(x^2), data = train_data)
    fit_exp <- glm(BT ~ x, family = gaussian(link = "log"), data = train_data)
    
    # Predict on hold-out test experiment
    pred_lin <- predict(fit_lin, newdata = test_data)
    pred_poly <- predict(fit_poly, newdata = test_data)
    pred_exp <- predict(fit_exp, newdata = test_data, type = "response")
    
    data.table(
      trial = tr,
      index_name = idx,
      BT_obs = test_data$BT,
      pred_lin = pred_lin,
      pred_poly = pred_poly,
      pred_exp = pred_exp
    )
  }))
  
  # Calculate out-of-sample CV performance metrics for each model type
  models <- c("Linear", "Quadratic", "Exponential")
  
  rbindlist(lapply(models, function(m_type) {
    
    pred_col <- switch(
      m_type,
      "Linear" = fold_predictions$pred_lin,
      "Quadratic" = fold_predictions$pred_poly,
      "Exponential" = fold_predictions$pred_exp
    )
    
    res <- fold_predictions$BT_obs - pred_col
    rmse_cv <- sqrt(mean(res^2, na.rm = T))
    mae_cv <- mean(abs(res), na.rm = T)
    r2_cv <- cor(fold_predictions$BT_obs, pred_col, use = "complete.obs")^2
    
    data.table(
      index_name = idx,
      model_type = m_type,
      cv_r2 = r2_cv, # R2
      cv_rmse = rmse_cv, # RMSE
      cv_r_rmse_perc = (rmse_cv / mean_bt_obs) * 100, # relative RMSE
      cv_mae = mae_cv, # MAE
      cv_r_mae_perc = (mae_cv / mean_bt_obs) * 100 # relative MAE
    )
  }))
}))

# Round numeric columns to 3 decimal places
num_cols <- names(loeo_cv_results)[sapply(loeo_cv_results, is.numeric)]
loeo_cv_results[, (num_cols) := lapply(.SD, round, 3), .SDcols = num_cols]

# Order by lowest CV-RMSE
setorder(loeo_cv_results, cv_rmse)
print(loeo_cv_results)
library(writexl)
write_xlsx(loeo_cv_results, "outputs/resultado_iv_loeo.xlsx")

fit_final <- lm(BT ~ ndre + I(ndre^2), data = data_mean)
coef(fit_final)
a_param <- coef(fit_final)[[1]]
b_param <- coef(fit_final)[[2]]
c_param <- coef(fit_final)[[3]]

cat(sprintf("BT = %.3f + %.3f * x+ %.3f * x^2\n", a_param, b_param, c_param))


# Predict biomass
data_mean[, pred_BT := predict(fit_final, type = "response")]
data_mean[, residual := BT - pred_BT]

global_mean_bt <- mean(data_mean$BT, na.rm = T)

# Compute overall apparent fit metrics (full dataset)
rmse_val <- sqrt(mean(data_mean$residual^2, na.rm = T))
mae_val <- mean(abs(data_mean$residual), na.rm = T)

overall_metrics <- data.table(
  equation = sprintf("BT = %.3f + %.3f * NDRE + %.3f * NDRE^2", a_param, b_param, c_param),
  r2_fit = round(cor(data_mean$BT, data_mean$pred_BT, use = "complete.obs")^2, 3),
  rmse_fit = round(rmse_val, 2),
  r_rmse_perc = round((rmse_val / global_mean_bt) * 100, 2),
  mae_fit = round(mae_val, 2),
  r_mae_perc = round((mae_val / global_mean_bt) * 100, 2)
)
##############################---------------------------------###################
# Compute environmental decomposition (between vs within experiments)
# 1. Between-experiment (site averages)
between_dt <- data_mean[, .(
  bt_obs_mean  = mean(BT, na.rm = T),
  bt_pred_mean = mean(pred_BT, na.rm = T)
), by = ensayo]

res_btw <- between_dt$bt_obs_mean - between_dt$bt_pred_mean
mean_bt_btw <- mean(between_dt$bt_obs_mean, na.rm = T)
rmse_btw <- sqrt(mean(res_btw^2, na.rm = T))
mae_btw <- mean(abs(res_btw), na.rm = T)

# 2. Within-experiment
within_dt <- data_mean[, {
  res <- BT - pred_BT
  m_bt <- mean(BT, na.rm = T)
  rmse_w <- sqrt(mean(res^2, na.rm = T))
  mae_w <- mean(abs(res), na.rm = T)
  
  .(
    r2_within = cor(BT, pred_BT, use = "complete.obs")^2,
    rmse_within = rmse_w,
    r_rmse_within_perc = (rmse_w / m_bt) * 100,
    mae_within = mae_w,
    r_mae_within_perc = (mae_w / m_bt) * 100
  )
}, by = ensayo]

# Table
env_decomposition <- data.table(
  # Between-experiment
  r2_between = round(cor(between_dt$bt_obs_mean, between_dt$bt_pred_mean, use = "complete.obs")^2, 3),
  rmse_between = round(rmse_btw, 2),
  r_rmse_between_perc = round((rmse_btw / mean_bt_btw) * 100, 2),
  mae_between = round(mae_btw, 2),
  r_mae_between_perc = round((mae_btw / mean_bt_btw) * 100, 2),
  
  # Within-experiment (averaged across all trials)
  mean_r2_within = round(mean(within_dt$r2_within, na.rm = T), 3),
  mean_rmse_within = round(mean(within_dt$rmse_within, na.rm = T), 2),
  mean_r_rmse_within_perc = round(mean(within_dt$r_rmse_within_perc, na.rm = T), 2),
  mean_mae_within = round(mean(within_dt$mae_within, na.rm = T), 2),
  mean_r_mae_within_perc = round(mean(within_dt$r_mae_within_perc, na.rm = T), 2)
)


# Print summary outputs
# Aqui esta la informacion para presentar la performance within y between experiments
print(overall_metrics)
print(env_decomposition)

#Figure 3
PLOT1<-ggplot(data_mean, aes(x = ndre, y = BT)) +
  geom_point(aes(fill = ensayo), shape = 21, color = "black", size = 2.5, alpha = 0.8) +
  geom_smooth(
    method = "lm", 
    formula = y ~ poly(x, 2, raw = T), 
    color = "darkgreen", 
    linewidth = 1, 
    se = F
  ) +
  scale_fill_brewer(name = "Experiment", palette = "Set2") +
  labs(
    x = "NDRE",
    y = expression("Biomass (" * g ~ m^-2 * ")")
  ) +theme_bw(base_size = 14)+
  theme(legend.position = "bottom")
print(PLOT1)


# Data analysis for each experiment ####

fit_poly_ols <- function(sub_dt, trial_id) {
  
  mod <- lm(BT ~ poly(ndre, 2, raw = T), data = sub_dt)
  
  pred <- predict(mod)
  res <- sub_dt$BT - pred
  mean_bt <- mean(sub_dt$BT, na.rm = T)
  
  # Coefficients
  co <- coef(mod)
  b0 <- round(co[1], 2)
  b1 <- round(co[2], 2)
  b2 <- round(co[3], 2)
  
  s1 <- if (b1 >= 0) "+" else "-"
  s2 <- if (b2 >= 0) "+" else "-"
  
  eq_str <- sprintf("BT = %.2f %s %.2f*NDRE %s %.2f*NDRE^2", b0, s1, abs(b1), s2, abs(b2))
  
  r_within <- cor(sub_dt$ndre, sub_dt$BT, use = "complete.obs")
  
  # Metrics
  rmse_val <- sqrt(mean(res^2, na.rm = T))
  mae_val <- mean(abs(res), na.rm = T)
  r2_val <- summary(mod)$r.squared
  
  data.table(
    ensayo = trial_id,
    obs = nrow(sub_dt),
    ecuacion     = eq_str,
    r_within     = round(r_within, 3),
    r2 = round(r2_val, 3),
    rmse = round(rmse_val, 2),
    r_rmse_perc = round((rmse_val / mean_bt) * 100, 2),
    mae = round(mae_val, 2),
    r_mae_perc = round((mae_val / mean_bt) * 100, 2)
  )
}


ols_results <- rbindlist(lapply(unique(data_mean$ensayo), function(tr) {
  fit_poly_ols(data_mean[ensayo == tr], tr)
}))

print(ols_results)
#write_xlsx(ols_results, "outputs/resultado_ols.xlsx")


# Model comparison: full model (with "experiment" parameter) vs. reduced model (without "exp" parameter)
modelo_full <- lm(BT ~ poly(ndre, 2) * ensayo, data = data_mean)
modelo_int <- lm(BT ~ poly(ndre, 2) + ensayo, data = data_mean)
modelo_red <- lm(BT ~ poly(ndre, 2), data = data_mean)
anova(modelo_red, modelo_int, modelo_full)

boxplot(residuals(modelo_full) ~ ensayo, data = data_mean)
boxplot(residuals(modelo_red) ~ ensayo, data = data_mean)

data_mean$resid_pooled <- residuals(modelo_red)
#Figure S2
PLOT3<-ggplot(data_mean, aes(x = ensayo, y = resid_pooled, fill = ensayo)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  #geom_jitter(width = 0.15, size = 1.8, alpha = 0.5, colour = "black") +
  scale_fill_brewer(palette = "Set2") +
  labs(
    x = "Experiment",
    y = expression(paste("Residual (observed - predicted biomass, ", g~m^-2, ")"))
  ) +
  theme_bw(base_size = 14) + 
   theme(    legend.position = "none",
    axis.title = element_text(size = 16),         # títulos de los ejes
    axis.text  = element_text(size = 14, colour = "black")  # números y etiquetas de los ejes
  )
ggsave( filename = "plots/plot3.svg", plot = PLOT3, device = "svg", width = 10, height = 7,units = "in")
