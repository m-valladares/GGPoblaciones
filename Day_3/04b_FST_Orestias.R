# ==============================================================================
# 04b. ESTRUCTURA GENÉTICA EN ORESTIAS: FST Y dXY ENTRE PARES DE ESPECIES
#     Divergencia antigua (Ascotán–Carcote) vs. divergencia reciente (Lauca–Chungará)
# ==============================================================================
# Entrada: datos/04_estructura/ (FST_*.weir.fst, FST_*.log y orestias_dxy.txt de pixy)
#          datos/03_diversidad/orestias_pi.txt (pi de cada especie, de la guía 03)
# Salida:  figuras/04_estructura/
# Antes de correr: Session > Set Working Directory > To Source File Location
# ==============================================================================

source("00_config_local.R")
dir_out <- carpeta_figuras("04_estructura")

# Los dos pares de especies: nombre del archivo (prefijo) y etiqueta
comparaciones <- tibble(
  prefijo     = c("FST_Antigua_Ascotan_Carcote", "FST_Reciente_Lauca_Chungara"),
  Comparacion = c("Divergencia antigua: Ascotán–Carcote", "Divergencia reciente: Lauca–Chungará"),
  color       = c("#E41A1C", "#377EB8")
)
comparaciones$Comparacion <- factor(comparaciones$Comparacion, levels = comparaciones$Comparacion)

exigir_archivos(c(file.path(dir_estr, paste0(comparaciones$prefijo, ".weir.fst")),
                  file.path(dir_estr, paste0(comparaciones$prefijo, ".log"))))

# ==============================================================================
# 1. FUNCIONES
# ==============================================================================

# Extrae el FST (weighted o mean) desde el archivo .log de vcftools
extraer_fst <- function(archivo_log, tipo = c("weighted", "mean")) {
  tipo <- match.arg(tipo)
  lineas <- readLines(archivo_log)
  patron <- paste0("Weir and Cockerham ", tipo, " Fst estimate:")
  linea <- lineas[grepl(patron, lineas, fixed = TRUE)]
  if (length(linea) == 0) {
    warning("No encontré el FST ", tipo, " en ", archivo_log)
    return(NA_real_)
  }
  as.numeric(sub(".*: *", "", tail(linea, 1)))
}

# Lee el FST por sitio. vcftools escribe "-nan" en sitios no informativos.
leer_fst_sitio <- function(prefijo) {
  read.table(file.path(dir_estr, paste0(prefijo, ".weir.fst")), header = TRUE,
             na.strings = c("NA", "nan", "-nan", "NaN")) %>%
    filter(!is.na(WEIR_AND_COCKERHAM_FST))
}

# ==============================================================================
# 2. FST GLOBAL (desde los .log)
# ==============================================================================
resumen_log <- comparaciones %>%
  mutate(Fst_Weighted = map_dbl(prefijo, ~ extraer_fst(file.path(dir_estr, paste0(.x, ".log")), "weighted")),
         Fst_Mean     = map_dbl(prefijo, ~ extraer_fst(file.path(dir_estr, paste0(.x, ".log")), "mean")))

cat("Valores de FST global:\n")
print(resumen_log %>% select(Comparacion, Fst_Weighted, Fst_Mean))

# ==============================================================================
# 3. FST POR SITIO: DENSIDAD COMPARATIVA
# ==============================================================================
fst_total <- map2_dfr(comparaciones$prefijo, comparaciones$Comparacion,
                      ~ leer_fst_sitio(.x) %>% mutate(Comparacion = .y)) %>%
  mutate(Comparacion = factor(Comparacion, levels = levels(comparaciones$Comparacion)),
         # Los FST negativos por sitio son ruido de muestreo alrededor de 0;
         # solo para graficar los llevamos a 0 (los .log usan los valores originales).
         FST_plot = pmax(WEIR_AND_COCKERHAM_FST, 0))

colores_comp <- setNames(comparaciones$color, comparaciones$Comparacion)

g_dens <- ggplot(fst_total, aes(x = FST_plot, fill = Comparacion)) +
  geom_density(alpha = 0.5) +
  geom_vline(data = resumen_log, aes(xintercept = Fst_Weighted, color = Comparacion),
             linetype = "dashed", linewidth = 1, show.legend = FALSE) +
  geom_text(data = resumen_log,
            aes(x = Fst_Weighted, y = Inf, color = Comparacion,
                label = paste("FST global =", round(Fst_Weighted, 3))),
            vjust = c(1.5, 3.5), hjust = -0.05, show.legend = FALSE) +
  scale_fill_manual(values = colores_comp) +
  scale_color_manual(values = colores_comp) +
  labs(title = "Diferenciación genómica en Orestias: divergencia antigua vs. reciente",
       subtitle = "Líneas punteadas: FST ponderado (weighted) de cada comparación",
       x = expression(italic(F)[ST] ~ "por sitio"), y = "Densidad", fill = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave(file.path(dir_out, "FST_Densidad_Orestias.png"), g_dens, width = 8, height = 6, dpi = 300)

# ==============================================================================
# 4. PAISAJE DE DIVERGENCIA (los 50 scaffolds con más SNPs)
# ==============================================================================
# Sin un genoma ensamblado en cromosomas, usamos los scaffolds en el eje X.
# Graficamos los 50 scaffolds con más SNPs (suelen ser los más largos).

n_scaffolds <- 50

lista_ordenada <- fst_total %>%
  distinct(CHROM, POS) %>%
  count(CHROM, sort = TRUE) %>%
  slice_head(n = n_scaffolds) %>%
  pull(CHROM) %>%
  as.character()

fst_paisaje <- fst_total %>%
  filter(CHROM %in% lista_ordenada) %>%
  mutate(CHROM = factor(CHROM, levels = lista_ordenada),
         # colores alternados por scaffold: color de la comparación / gris
         color_punto = ifelse(as.integer(CHROM) %% 2 == 1,
                              colores_comp[as.character(Comparacion)], "grey60"))

g_paisaje <- ggplot(fst_paisaje, aes(x = POS, y = FST_plot)) +
  geom_point(aes(color = color_punto), alpha = 0.5, size = 0.8) +
  scale_color_identity() +
  geom_hline(data = resumen_log, aes(yintercept = Fst_Weighted),
             linetype = "dashed", color = "black", linewidth = 0.7) +
  facet_grid(Comparacion ~ CHROM, scales = "free_x", space = "free_x") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.5)) +
  labs(title = "Paisaje de divergencia genómica: Orestias",
       subtitle = paste0("Los ", n_scaffolds, " scaffolds con más SNPs, ordenados de mayor a menor número de SNPs. ",
                         "Línea punteada: FST global"),
       x = "Posición genómica (scaffolds)", y = expression(italic(F)[ST])) +
  theme_bw() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.spacing.x = unit(0, "lines"),    # pega los scaffolds entre sí
        panel.spacing.y = unit(1.5, "lines"),  # separa los dos paneles
        strip.background = element_blank(),
        strip.text.x = element_blank(),
        panel.grid = element_blank())

ggsave(file.path(dir_out, "FST_por_sitio.png"), g_paisaje, width = 14, height = 8, dpi = 300)

# ==============================================================================
# 5. SITIOS CON FST MÁS ALTO (para discutir, NO son outliers confirmados)
# ==============================================================================
resumen_sitios <- fst_total %>%
  group_by(Comparacion) %>%
  summarize(n_SNPs = n(),
            n_FST_igual_1 = sum(WEIR_AND_COCKERHAM_FST >= 0.999),
            prop_FST_igual_1 = mean(WEIR_AND_COCKERHAM_FST >= 0.999),
            percentil_99 = quantile(WEIR_AND_COCKERHAM_FST, 0.99),
            .groups = "drop")

cat("\nResumen de FST por sitio:\n")
print(resumen_sitios)

top_1pct <- fst_total %>%
  group_by(Comparacion) %>%
  filter(WEIR_AND_COCKERHAM_FST >= quantile(WEIR_AND_COCKERHAM_FST, 0.99)) %>%
  arrange(Comparacion, desc(WEIR_AND_COCKERHAM_FST)) %>%
  select(Comparacion, CHROM, POS, WEIR_AND_COCKERHAM_FST)

write.csv(top_1pct, file.path(dir_out, "FST_top1pct_sitios.csv"), row.names = FALSE)
cat("\nSitios en la tabla del 1% superior por comparación:\n")
print(count(top_1pct, Comparacion))
# Si el percentil 99 es 1, la tabla incluye TODOS los sitios con FST = 1 (empates),
# así que puede tener bastante más del 1% de los SNPs.
# Recuerda: con un FST de fondo alto, la deriva por sí sola genera muchos sitios
# con FST = 1. Para hablar de selección hay que usar pcadapt, BayeScan u OutFLANK.

# ==============================================================================
# 6. DIVERGENCIA ABSOLUTA (dXY) Y NETA (dA) CON PIXY
# ==============================================================================
# FST es relativo: depende de la diversidad dentro de cada especie.
# dXY es absoluto: diferencias por sitio ENTRE especies; refleja el tiempo desde
# la separación (más la diversidad ancestral).
# dA = dXY - (piX + piY) / 2 descuenta la diversidad ancestral (Nei).
#
# Como con pi, el valor de cada par se calcula sumando numeradores
# (count_diffs) y denominadores (count_comparisons) de todas las ventanas.

archivo_dxy <- file.path(dir_estr, "orestias_dxy.txt")
archivo_pi  <- file.path(dir_div, "orestias_pi.txt")
exigir_archivos(c(archivo_dxy, archivo_pi))

# Especies de cada par (como aparecen en pixy_poblaciones.txt)
pares_especies <- comparaciones %>%
  mutate(Especie1 = c("Ascotan", "Lauca"),
         Especie2 = c("Carcote", "Chungara")) %>%
  select(Comparacion, Especie1, Especie2, color)

dxy_ventanas <- read.delim(archivo_dxy, na.strings = c("NA", "nan", "NaN")) %>%
  # pixy puede escribir el par en cualquier orden: lo normalizamos
  mutate(clave = map2_chr(pop1, pop2, ~ paste(sort(c(.x, .y)), collapse = "-")))

pares_especies <- pares_especies %>%
  mutate(clave = map2_chr(Especie1, Especie2, ~ paste(sort(c(.x, .y)), collapse = "-")))

no_encontrados <- setdiff(pares_especies$clave, dxy_ventanas$clave)
if (length(no_encontrados) > 0) {
  stop("No encontré estos pares en orestias_dxy.txt: ", paste(no_encontrados, collapse = ", "),
       ". Revisa los nombres de las especies en pixy_poblaciones.txt.")
}

dxy_ventanas <- dxy_ventanas %>%
  inner_join(pares_especies %>% select(clave, Comparacion), by = "clave")

resumen_dxy <- dxy_ventanas %>%
  group_by(Comparacion) %>%
  summarize(dXY = sum(count_diffs, na.rm = TRUE) / sum(count_comparisons, na.rm = TRUE),
            Sitios_dXY = sum(no_sites, na.rm = TRUE),
            .groups = "drop")

# pi de cada especie (misma salida de pixy que en la guía 03)
pi_especie <- read.delim(archivo_pi, na.strings = c("NA", "nan", "NaN")) %>%
  group_by(pop) %>%
  summarize(pi = sum(count_diffs, na.rm = TRUE) / sum(count_comparisons, na.rm = TRUE),
            .groups = "drop")

tabla_divergencia <- pares_especies %>%
  select(Comparacion, Especie1, Especie2) %>%
  left_join(resumen_log %>% select(Comparacion, Fst_Weighted), by = "Comparacion") %>%
  left_join(resumen_dxy, by = "Comparacion") %>%
  left_join(pi_especie %>% rename(Especie1 = pop, pi_Especie1 = pi), by = "Especie1") %>%
  left_join(pi_especie %>% rename(Especie2 = pop, pi_Especie2 = pi), by = "Especie2") %>%
  mutate(dA = dXY - (pi_Especie1 + pi_Especie2) / 2)

cat("\n==================== DIVERGENCIA ENTRE PARES DE ESPECIES ====================\n")
print(as.data.frame(tabla_divergencia %>%
  mutate(across(c(dXY, pi_Especie1, pi_Especie2, dA), ~ signif(.x, 3)),
         Fst_Weighted = round(Fst_Weighted, 3))))

razones <- tabla_divergencia %>% arrange(Comparacion)
cat("\nRazón antigua / reciente:\n")
cat("  FST: ", round(razones$Fst_Weighted[1] / razones$Fst_Weighted[2], 2), "\n")
cat("  dXY: ", round(razones$dXY[1] / razones$dXY[2], 2), "\n")
cat("  dA:  ", round(razones$dA[1] / razones$dA[2], 2), "\n")

write.csv(tabla_divergencia, file.path(dir_out, "Divergencia_FST_dXY_dA.csv"), row.names = FALSE)

# --- Gráfico: FST, dXY y dA lado a lado ---
g_divergencia <- tabla_divergencia %>%
  select(Comparacion, `F[ST]` = Fst_Weighted, `d[XY]` = dXY, `d[A]` = dA) %>%
  pivot_longer(-Comparacion, names_to = "Medida", values_to = "Valor") %>%
  mutate(Medida = factor(Medida, levels = c("F[ST]", "d[XY]", "d[A]"))) %>%
  ggplot(aes(x = Comparacion, y = Valor, fill = Comparacion)) +
  geom_col(alpha = 0.85, width = 0.6) +
  geom_text(aes(label = signif(Valor, 3)), vjust = -0.4, size = 3.5) +
  facet_wrap(~ Medida, scales = "free_y", labeller = label_parsed) +
  scale_fill_manual(values = colores_comp) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Divergencia relativa (FST) y absoluta (dXY, dA)",
       subtitle = "dXY y dA calculados con pixy sobre todos los sitios (variables e invariantes)",
       x = NULL, y = NULL, fill = NULL) +
  theme_minimal() +
  theme(axis.text.x = element_blank(), legend.position = "bottom")

ggsave(file.path(dir_out, "Divergencia_FST_dXY_dA.png"), g_divergencia, width = 10, height = 5, dpi = 300)

# --- Gráfico: dXY por ventana genómica (ventanas con suficientes sitios) ---
min_sitios_ventana <- 500

g_dxy_ventanas <- dxy_ventanas %>%
  filter(!is.na(avg_dxy), no_sites >= min_sitios_ventana) %>%
  ggplot(aes(x = Comparacion, y = avg_dxy, fill = Comparacion)) +
  geom_violin(alpha = 0.5, scale = "width") +
  geom_boxplot(width = 0.15, outlier.size = 0.5) +
  geom_point(data = resumen_dxy, aes(y = dXY), shape = 23, size = 3, fill = "white") +
  scale_fill_manual(values = colores_comp) +
  labs(title = "dXY por ventana genómica (100 kb)",
       subtitle = paste0("Ventanas con al menos ", min_sitios_ventana,
                         " sitios; rombo blanco: dXY del par de especies"),
       x = NULL, y = expression(d[XY] ~ "por sitio")) +
  theme_minimal() +
  theme(legend.position = "none")

ggsave(file.path(dir_out, "dXY_ventanas.png"), g_dxy_ventanas, width = 8, height = 6, dpi = 300)

# ==============================================================================
# MENSAJE FINAL
# ==============================================================================
cat("\n--- Análisis de FST y dXY finalizado ---\n")
for (i in seq_len(nrow(tabla_divergencia))) {
  cat("-", as.character(tabla_divergencia$Comparacion[i]),
      ": FST =", round(tabla_divergencia$Fst_Weighted[i], 3),
      "| dXY =", signif(tabla_divergencia$dXY[i], 3),
      "| dA =", signif(tabla_divergencia$dA[i], 3), "\n")
}
cat("Figuras en:", dir_out, "\n")
