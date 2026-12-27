## ============================================================
## NG ~ TCC y NG ~ Biomasa: ajuste simple + metricas completas,
## desglose por experimento, e intervalos de prediccion.
## ============================================================

library(dplyr)
library(ggplot2)

# ================================================================
# 1) Ajuste de los dos modelos sobre el dataset completo
# ================================================================

modelo_tcc <- lm(NG ~ tcc_iv_ls, data = TCC_IV_2)
modelo_bt  <- lm(NG ~ BT_iv_ls, data = TCC_IV_2)

summary(modelo_tcc)
summary(modelo_bt)

# ================================================================
# 2) Metricas globales, con chequeo explicito de magnitud/unidades
# ================================================================

calcular_metricas <- function(modelo, data) {
  obs <- data$NG
  pred <- predict(modelo)
  resid <- obs - pred
  
  mean_obs <- mean(obs, na.rm = TRUE)
  rmse <- sqrt(mean(resid^2, na.rm = TRUE))
  mae  <- mean(abs(resid), na.rm = TRUE)
  
  tibble::tibble(
    n = length(obs),
    mean_NG_observado = mean_obs,
    R2 = summary(modelo)$r.squared,
    RMSE = rmse,
    R_RMSE_perc = 100 * rmse / mean_obs,
    MAE = mae,
    R_MAE_perc = 100 * mae / mean_obs
  )
}

metricas_tcc <- calcular_metricas(modelo_tcc, TCC_IV_2)
metricas_bt  <- calcular_metricas(modelo_bt, TCC_IV_2)

cat("=== NG ~ TCC ===\n"); print(metricas_tcc)
cat("\n=== NG ~ Biomasa ===\n"); print(metricas_bt)

# ================================================================
# 3) Desempeño DENTRO de cada experimento (pedido explicito del revisor)
# ================================================================

metricas_por_experimento <- function(modelo, data, nombre_modelo) {
  data %>%
    mutate(pred = predict(modelo, newdata = data),
           resid = NG - pred) %>%
    group_by(ensayo) %>%
    summarise(
      n = n(),
      mean_NG = mean(NG, na.rm = TRUE),
      RMSE = sqrt(mean(resid^2, na.rm = TRUE)),
      R_RMSE_perc = 100 * sqrt(mean(resid^2, na.rm = TRUE)) / mean(NG, na.rm = TRUE),
      MAE = mean(abs(resid), na.rm = TRUE),
      R_MAE_perc = 100 * mean(abs(resid), na.rm = TRUE) / mean(NG, na.rm = TRUE)
    ) %>%
    mutate(modelo = nombre_modelo)
}

metricas_experimento_tcc <- metricas_por_experimento(modelo_tcc, TCC_IV_2, "NG~TCC")
metricas_experimento_bt  <- metricas_por_experimento(modelo_bt, TCC_IV_2, "NG~Biomasa")

print(metricas_experimento_tcc, n = Inf)
print(metricas_experimento_bt, n = Inf)

## ============================================================
## 4) Intervalos de CONFIANZA y de PREDICCION 
## ============================================================

calcular_bandas <- function(modelo, data, var_x, n_grid = 200) {
  # Grilla limitada al rango observado de X (sin extrapolar las bandas)
  grilla <- data.frame(seq(min(data[[var_x]], na.rm = TRUE),
                           max(data[[var_x]], na.rm = TRUE),
                           length.out = n_grid))
  names(grilla) <- var_x
  
  ic <- predict(modelo, newdata = grilla, interval = "confidence", level = 0.95)
  ip <- predict(modelo, newdata = grilla, interval = "prediction", level = 0.95)
  
  cbind(grilla,
        fit    = ic[, "fit"],
        ic_inf = ic[, "lwr"], ic_sup = ic[, "upr"],
        ip_inf = ip[, "lwr"], ip_sup = ip[, "upr"])
}

bandas_tcc <- calcular_bandas(modelo_tcc, TCC_IV_2, "tcc_iv_ls")
bandas_bt  <- calcular_bandas(modelo_bt,  TCC_IV_2, "BT_iv_ls")

## *** VALIDACION NUMERICA de las bandas ***
## (a) El IP tiene que ser mas ancho que el IC en todo el rango.
## (b) Cobertura empirica: % de puntos observados dentro del IP 95%.
##     Deberia estar cerca de 95%. Si un experimento queda muy por
##     debajo (ej. A), el IP del modelo comun no captura bien su
##     incertidumbre y conviene mencionarlo en la carta/discusion.
chequear_IP <- function(modelo, data, bandas, nombre) {
  ip_obs <- predict(modelo, newdata = data, interval = "prediction", level = 0.95)
  dentro <- data$NG >= ip_obs[, "lwr"] & data$NG <= ip_obs[, "upr"]
  
  cat("\n===", nombre, "===\n")
  cat("IP mas ancho que IC en todo el rango:",
      all((bandas$ip_sup - bandas$ip_inf) > (bandas$ic_sup - bandas$ic_inf)), "\n")
  cat("Semiancho medio del IP (granos m-2):",
      round(mean((bandas$ip_sup - bandas$ip_inf) / 2)), "\n")
  cat("Cobertura global del IP 95% (%):", round(100 * mean(dentro, na.rm = TRUE), 1), "\n")
  print(
    data.frame(ensayo = data$ensayo, dentro = dentro) %>%
      group_by(ensayo) %>%
      summarise(n = n(), cobertura_IP_perc = round(100 * mean(dentro, na.rm = TRUE), 1))
  )
}

chequear_IP(modelo_tcc, TCC_IV_2, bandas_tcc, "NG ~ TCC")
chequear_IP(modelo_bt,  TCC_IV_2, bandas_bt,  "NG ~ Biomasa")
## ============================================================
## Graficos: NG ~ TCC y NG ~ Biomasa, con recta ajustada y
## coloreados por ensayo
## ============================================================

library(ggplot2)

plot_NG_TCC <- ggplot() +
  # IP 95% (banda exterior, clara)
  geom_ribbon(data = bandas_tcc, aes(x = tcc_iv_ls, ymin = ip_inf, ymax = ip_sup),
              fill = "grey88") +
  # IC 95% (banda interior, oscura)
  geom_ribbon(data = bandas_tcc, aes(x = tcc_iv_ls, ymin = ic_inf, ymax = ic_sup),
              fill = "grey65") +
  # Recta ajustada (modelo comun)
  geom_line(data = bandas_tcc, aes(x = tcc_iv_ls, y = fit), colour = "black", linewidth = 1) +
  geom_point(data = TCC_IV_2, aes(x = tcc_iv_ls, y = NG, colour = ensayo),
             size = 2.2, alpha = 0.7) +
  labs(x = expression(paste("Estimated crop growth rate (g ", m^-2, " ", day^-1, ")")),
       y = expression(Observed~grain~number~(grains~m^-2)),
       colour = "Experiment") +
  scale_color_brewer(name = "Experiments", palette = "Paired") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +  # sin margen abajo, 5% arriba
  coord_cartesian(ylim = c(0, NA)) +
  theme_bw(base_size = 14) +
  theme(legend.position = "bottom")

print(plot_NG_TCC)

plot_NG_BT <- ggplot() +
  geom_ribbon(data = bandas_bt, aes(x = BT_iv_ls, ymin = ip_inf, ymax = ip_sup),
              fill = "grey88") +
  geom_ribbon(data = bandas_bt, aes(x = BT_iv_ls, ymin = ic_inf, ymax = ic_sup),
              fill = "grey65") +
  geom_line(data = bandas_bt, aes(x = BT_iv_ls, y = fit), colour = "black", linewidth = 1) +
  geom_point(data = TCC_IV_2, aes(x = BT_iv_ls, y = NG, colour = ensayo),
             size = 2.2, alpha = 0.7) +
  labs(x = expression(paste("Estimated accumulated biomass (g ", m^-2, ")")),
       y = expression(Observed~grain~number~(grains~m^-2)),
       colour = "Experiment") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +  # sin margen abajo, 5% arriba
  coord_cartesian(ylim = c(0, NA)) +
  scale_color_brewer(name = "Experiments", palette = "Paired") +
  theme_bw(base_size = 14) +
  theme(legend.position = "bottom")

print(plot_NG_BT)

# ---- Figure 5 ----
library(patchwork)
 PLOT4<-(plot_NG_TCC | plot_NG_BT) + plot_layout(guides = "collect") & theme(legend.position = "bottom")

