library(dplyr)
library(purrr)
library(readxl)
library(tidyverse)
library(paletteer)
theme_set(theme_bw())
zmargin <- theme(panel.spacing = unit(0, "lines"))

setwd("E:/Trigo analisis imagenes/")
###################datos ##################3

datosIV_new<- read_excel('./data/datosIV_new.xlsx')
clima_iv<- read_excel('./data/clima_iv.xlsx')

###########curva loess #################################
##previo cargar 1) archivo clima 2) datis_IV_new 3) TRIGO_IV

fun <- function (x) {
  primer_ensayo <- strsplit(x, "_")[[1]][1]
  
  sub_clima_iv <- subset(clima_iv, ensayo == primer_ensayo)
  dds_full <- seq(min(sub_clima_iv$dds), max(sub_clima_iv$dds), by = 1)
  
  datos_x <- subset(datosIV_new, ensayo_tratamiento == x)
  
  pred <- tryCatch({
    if (!("ndre" %in% names(datos_x))) {
      stop("columna 'ndre' no existe en datosIV_new para este grupo")
    }
    
    datos_var <- datos_x[!is.na(datos_x$ndre), c("dds", "ndre")]
    n_validos <- nrow(datos_var)
    n_dds_unicos <- length(unique(datos_var$dds))
    
    if (n_validos < 3 || n_dds_unicos < 3) {
      stop("insuficientes puntos validos (<3 vuelos)")
    }
    
    rango_min <- min(datos_var$dds, na.rm = TRUE)
    rango_max <- max(datos_var$dds, na.rm = TRUE)
    
    resultado <- suppressWarnings({
      if (n_dds_unicos < 4) {
        # *** 3 vuelos (C): ajuste cuadratico sobre todas las parcelas ***
        modelo <- lm(ndre ~ dds + I(dds^2), data = datos_var)
        predict(modelo, newdata = data.frame(dds = dds_full))
      } else {
        # *** >= 4 vuelos (A, B, D, G/H): LOESS ***
        modelo <- loess(ndre ~ dds, data = datos_var, span = 0.50, degree = 1)
        predict(modelo, newdata = data.frame(dds = dds_full))
      }
    })
    
    resultado[dds_full < rango_min | dds_full > rango_max] <- NA
    resultado
  }, error = function(e) {
    rep(NA_real_, length(dds_full))
  })
  
  data.frame(
    ensayo_tratamiento = x,
    ndre_predicha   = pred,
    dds             = dds_full
  )
}
resultado_ndre <- do.call(rbind, lapply(unique(datosIV_new$ensayo_tratamiento), fun))%>%
  separate(col=ensayo_tratamiento, into=c('ensayo', 'tratamiento'), sep='_') %>%
  mutate(tratamiento = recode(tratamiento,
                              "Bg" = "Bg 750",
                              "Peg" = "Peregrino"))
##  unir el set de datos

global_IV2 <- clima_iv %>%
  left_join(
    resultado_ndre %>% dplyr::select(ensayo, tratamiento, ndre_predicha, dds),
    by = c("dds" = "dds", "ensayo" = "ensayo")
  ) %>%
  filter(!is.na(ndre_predicha)) %>%
  arrange(ensayo, tratamiento, dds) %>%
  group_by(ensayo, tratamiento) %>%
  mutate(
    BT_iv_ls = 28.102 -447.500* ndre_predicha+10950.341*ndre_predicha^2,
    BT_ac  = cumsum(BT_iv_ls - lag(BT_iv_ls, default = first(BT_iv_ls))),
    BT_ac  = replace(BT_ac, 1, 0),
    BT_ac2 = (BT_iv_ls) + lag(BT_ac)
  ) %>%
  ungroup() %>%
  mutate(tratamiento = if_else(
    ensayo %in% c("C.1", "C.2", "C.3", "D.1", "D.2", "D.3", "D.4", "D.5"),
    str_extract(tratamiento, "^[^-]+"),
    tratamiento
  ))
global_IV2 <- global_IV2 %>%
  arrange(ensayo, tratamiento,  dds) %>%
  group_by(ensayo, tratamiento) %>%
  mutate(BT_iv_ls_mono = BT_iv_ls) %>%  
  group_modify(~ {
    idx_pc <- which(.x$periodo_critico == "SI")
    if (length(idx_pc) > 0) {
      .x$BT_iv_ls_mono[idx_pc] <- cummax(.x$BT_iv_ls[idx_pc])
    }
    .x
  }) %>%
  ungroup()
##### grafico ###############################3
graf_completo<- clima_iv %>%
  left_join(
    resultado_ndre %>% dplyr::select(ensayo, tratamiento, ndre_predicha, dds),
    by = c("dds" = "dds", "ensayo" = "ensayo")
  ) %>%
  filter(!is.na(ndre_predicha)) %>%
  arrange(ensayo, tratamiento, dds) %>%
  group_by(ensayo, tratamiento) %>%
  mutate(
    BT_iv_ls = 28.102 -447.500* ndre_predicha+10950.341*ndre_predicha^2,
    BT_ac  = cumsum(BT_iv_ls - lag(BT_iv_ls, default = first(BT_iv_ls))),
    BT_ac  = replace(BT_ac, 1, 0),
    BT_ac2 = (BT_iv_ls) + lag(BT_ac)
  ) %>%
  ungroup() %>%
  mutate(tratamiento = if_else(
    ensayo %in% c("C.1", "C.2", "C.3", "D.1", "D.2", "D.3", "D.4", "D.5"),
    str_extract(tratamiento, "^[^-]+"),
    tratamiento ))
graf_filtrado<- global_IV2 %>%
  filter(periodo_critico == "SI")
plot_BT_mono <- ggplot(graf_completo,
                       aes(x = dds, y = BT_iv_ls , colour = ensayo,
                           group = interaction(ensayo, tratamiento))) +
  geom_line(na.rm = TRUE) +
  labs(x = "Day after sowing",
       y = expression(paste("Estimated biomass"," ","(",g," ",m^-2,")"))) +
  scale_x_continuous(limits = c(0, NA)) +
  scale_y_continuous(limits = c(0, NA)) +
  theme_classic() + scale_color_paletteer_d("rcartocolor::Safe" )+
  theme(
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    legend.position = "none")
print(plot_BT_mono)
plot_TCC_MONO <- ggplot(graf_filtrado,
                        aes(x = dds, y = BT_iv_ls_mono, colour = ensayo,
                            group = interaction(ensayo, tratamiento))) +
  geom_line(na.rm = TRUE) +
  labs(x = "Day after sowing",
       y = expression(paste("Estimated biomass"," ","(",g," ",m^-2,")")),
       colour = "Experiments") +   # <-- ACA se cambia el titulo de la leyenda
  scale_x_continuous(limits = c(0, NA)) +
  scale_y_continuous(limits = c(0, NA)) +
  theme_classic() +
  scale_color_paletteer_d("rcartocolor::Safe") +
  theme(
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 14),
    legend.position = "bottom")
print(plot_TCC_MONO)
##Figure 4
(conjunto<- plot_BT_mono + plot_TCC_MONO)


#####CALCULO TASA DE CRECIMIENTO ###################

TCC_IV <- global_IV2 %>%
  filter(periodo_critico == "SI") %>%
  arrange(ensayo, tratamiento,dds) %>% 
  group_by(tratamiento, ensayo) %>% 
  mutate(
    tcc_iv_ls = (BT_iv_ls_mono[which(tt_center == 0)] - min(BT_iv_ls_mono)) /
      (dds[which(tt_center == 0)] - dds[which.min(BT_iv_ls_mono)]),
    delta     = max(BT_iv_ls_mono) - min(BT_iv_ls_mono),
    BT_iv_min = min(BT_iv_ls_mono),
    BT_iv_ls  = BT_iv_ls_mono   # sobreescribimos BT_iv_ls con la version corregida
  ) %>%
  ungroup() %>%
  distinct() %>%
  left_join(
    trigo_IV_mean[, c("ensayo", "tratamiento",  "NG")],
    by = c("ensayo" = "ensayo", "tratamiento" = "tratamiento") )


TCC_IV_2<- TCC_IV %>% group_by(ensayo, tratamiento) %>%
  summarise(NG= mean(NG, na.rm = TRUE),
            BT_iv_ls= max(BT_iv_ls, na.rm = TRUE),
            BT_iv_min= mean(BT_iv_min, na.rm = TRUE),
            tcc_iv_ls= mean(tcc_iv_ls, na.rm = TRUE),
            BT_ac2= max(BT_ac2, na.rm = TRUE),
            BT_ac= max(BT_ac, na.rm = TRUE),
            delta = mean(delta, na.rm = TRUE),
            BT_iv_ls_mean= mean(BT_iv_ls, na.rm = TRUE)) %>%
  filter(ensayo %in% c("A", "B","C.1" ,"C.2", "C.3","D.2", "D.3", "D.4","D.5", "H")) %>% 
  filter ( ! is.na ( NG) ) %>%
  filter ( ! is.infinite (tcc_iv_ls ) )%>% ungroup()
#write_xlsx(TCC_IV_2, './data/TCC_IV.xlsx')


################### SPAN verification  ###########################
spans_candidatos <- c(0.2,0.50, 0.68, 0.8, 0.9)

# ---- 1) NDRE promedio por ensayo y dds (pooling todos los tratamientos/reps) ----
ndre_promedio <- datosIV_new %>%
  filter(!is.na(ndre)) %>%filter(!ensayo %in% c("C.1", "C.2", "C.3")) %>%
  group_by(ensayo, dds) %>%
  summarise(ndre_medio = mean(ndre, na.rm = TRUE), .groups = "drop")

# ---- 2) Ajustar LOESS con cada span, para cada ensayo, sobre el promedio ----
curvas_span_ensayo <- ndre_promedio %>%
  group_by(ensayo) %>%
  group_modify(~ {
    dds_seq <- seq(min(.x$dds), max(.x$dds), length.out = 100)
    map_dfr(spans_candidatos, function(s) {
      modelo <- tryCatch(
        loess(ndre_medio ~ dds, data = .x, span = s, degree = 1),
        error = function(e) NULL
      )
      if (is.null(modelo)) return(NULL)
      tibble(span = factor(s), dds = dds_seq,
             ndre_pred = predict(modelo, newdata = data.frame(dds = dds_seq)))
    })
  }) %>%
  ungroup()

# ---- 3) Grafico: curvas por span, faceteado por ensayo, con puntos promedio superpuestos ----
#Figure S3
plot_curvas<-ggplot() +
  geom_line(data = curvas_span_ensayo, aes(x = dds, y = ndre_pred, colour = span, linetype = span),
            linewidth = 1, alpha = 0.85) +
  geom_point(data = ndre_promedio, aes(x = dds, y = ndre_medio), colour = "black", size = 1.8) +
  facet_wrap(~ensayo, scales = "free") +
  labs(x = "Days after seed", y = "NDRE average",
       colour = "Span", linetype = "Span") +
  theme_classic() +
  theme(strip.text = element_text(size = 11))