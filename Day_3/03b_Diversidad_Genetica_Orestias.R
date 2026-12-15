# ==============================================================================
# 03b. ANÁLISIS DE DIVERSIDAD GENÉTICA EN ORESTIAS
# ==============================================================================
# Entrada: datos/03_diversidad/ (het_*.het y orestias_pi.txt de pixy)
#          y datos/metadatos_orestias.csv
# Salida:  figuras/03_diversidad/ (gráficos y tablas)
# Antes de correr: Session > Set Working Directory > To Source File Location
# ==============================================================================

source("00_config_local.R")
dir_out <- carpeta_figuras("03_diversidad")

archivos_het <- file.path(dir_div, paste0("het_", pob_niveles, ".het"))
archivo_het_global <- file.path(dir_div, "het_global.het")
archivo_pixy <- file.path(dir_div, "orestias_pi.txt")
exigir_archivos(c(archivos_het, archivo_het_global, archivo_pixy))

meta <- leer_metadatos()

# ==============================================================================
# 1. HETEROCIGOSIDAD Y ENDOGAMIA (FIS)
# ==============================================================================

# Lee un archivo .het de vcftools y calcula Ho y He por individuo
leer_het <- function(archivo) {
  read.table(archivo, header = TRUE, check.names = FALSE) %>%
    rename(O_HOM = `O(HOM)`, E_HOM = `E(HOM)`) %>%
    mutate(Ho = (N_SITES - O_HOM) / N_SITES,   # heterocigosidad observada
           He = (N_SITES - E_HOM) / N_SITES)   # heterocigosidad esperada (HWE)
}

# --- Por población: este F sí es un FIS ---
het_pop <- map2_dfr(archivos_het, pob_niveles,
                    ~ leer_het(.x) %>% mutate(Archivo_pob = .y))

# --- Global (las 4 poblaciones juntas): para comparar ---
het_global <- leer_het(archivo_het_global)

revisar_cruce(het_pop$INDV, meta, "Heterocigosidad")

het_pop <- inner_join(het_pop, meta, by = "INDV")

# Control: la población del archivo debe coincidir con la de los metadatos
discordantes <- filter(het_pop, as.character(Poblacion) != Archivo_pob)
if (nrow(discordantes) > 0) {
  warning("Hay individuos cuya población en los .txt no coincide con los metadatos: ",
          paste(discordantes$INDV, collapse = ", "))
}

# --- Gráfico 1: Heterocigosidad observada por población ---
g_ho <- ggplot(het_pop, aes(x = Poblacion, y = Ho, fill = Poblacion)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  escala_fill_pob +
  scale_x_discrete(labels = pob_etiquetas) +
  labs(title = "Heterocigosidad observada (Ho) por población",
       subtitle = "Cada punto es un individuo; Ho calculada sobre los SNPs del set de diversidad",
       y = "Ho", x = NULL) +
  theme_minimal() +
  theme(legend.position = "none")

ggsave(file.path(dir_out, "01_Heterocigosidad_Ho.png"), g_ho, width = 8, height = 6, dpi = 300)

# --- Gráfico 2: FIS por población vs. F global (efecto Wahlund) ---
F_comparacion <- bind_rows(
  het_pop %>% select(INDV, Poblacion, F) %>%
    mutate(Calculo = "Por población (FIS)"),
  het_global %>% select(INDV, F) %>%
    inner_join(meta, by = "INDV") %>%
    mutate(Calculo = "4 poblaciones juntas")
) %>%
  mutate(Calculo = factor(Calculo, levels = c("Por población (FIS)", "4 poblaciones juntas")))

g_fis <- ggplot(F_comparacion, aes(x = Poblacion, y = F, fill = Poblacion)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = 0.8) +
  facet_wrap(~ Calculo) +
  escala_fill_pob +
  scale_x_discrete(labels = pob_etiquetas) +
  labs(title = "Coeficiente de endogamia individual (F)",
       subtitle = "Izquierda: FIS dentro de cada población. Derecha: F con frecuencias del conjunto (incluye estructura)",
       y = "F", x = NULL) +
  theme_minimal() +
  theme(legend.position = "none")

ggsave(file.path(dir_out, "02_Endogamia_FIS_vs_global.png"), g_fis, width = 11, height = 6, dpi = 300)

# ==============================================================================
# 2. DIVERSIDAD NUCLEOTÍDICA POR SITIO (pixy, con sitios invariantes)
# ==============================================================================
# pixy entrega, para cada población y ventana, el numerador (count_diffs) y el
# denominador (count_comparisons) de pi. El pi de la población se calcula
# sumando ambos sobre todas las ventanas; NO promediando avg_pi.

pixy <- read.delim(archivo_pixy, na.strings = c("NA", "nan", "NaN")) %>%
  mutate(Poblacion = factor(pop, levels = pob_niveles))

if (any(is.na(pixy$Poblacion))) {
  warning("Hay poblaciones en orestias_pi.txt que no están en pob_niveles: ",
          paste(unique(pixy$pop[is.na(pixy$Poblacion)]), collapse = ", "))
}

resumen_pixy <- pixy %>%
  filter(!is.na(Poblacion)) %>%
  group_by(Poblacion) %>%
  summarize(Sitios_pixy = sum(no_sites, na.rm = TRUE),
            Pi_sitio = sum(count_diffs, na.rm = TRUE) / sum(count_comparisons, na.rm = TRUE),
            .groups = "drop")

cat("\nPi por sitio (pixy):\n")
print(resumen_pixy)

# --- Gráfico 3: pi por sitio de cada población ---
g_pixy <- ggplot(resumen_pixy, aes(x = Poblacion, y = Pi_sitio, fill = Poblacion)) +
  geom_col(alpha = 0.8) +
  geom_text(aes(label = formatC(Pi_sitio, format = "e", digits = 2)), vjust = -0.4, size = 3.5) +
  escala_fill_pob +
  scale_x_discrete(labels = pob_etiquetas) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Diversidad nucleotídica por sitio (pixy)",
       subtitle = "Incluye los sitios invariantes y corrige por datos faltantes",
       x = NULL, y = expression(pi ~ "por sitio")) +
  theme_minimal() +
  theme(legend.position = "none")

ggsave(file.path(dir_out, "03_Pi_por_sitio_pixy.png"), g_pixy, width = 8, height = 6, dpi = 300)

# --- Gráfico 4: variación de pi entre ventanas ---
# Solo ventanas con suficientes sitios; con pocos sitios, avg_pi es muy ruidoso.
min_sitios_ventana <- 500

g_ventanas <- pixy %>%
  filter(!is.na(Poblacion), !is.na(avg_pi), no_sites >= min_sitios_ventana) %>%
  ggplot(aes(x = Poblacion, y = avg_pi, fill = Poblacion)) +
  geom_violin(alpha = 0.5, scale = "width") +
  geom_boxplot(width = 0.15, outlier.size = 0.5) +
  geom_point(data = resumen_pixy, aes(y = Pi_sitio), shape = 23, size = 3, fill = "white") +
  escala_fill_pob +
  scale_x_discrete(labels = pob_etiquetas) +
  labs(title = "Variación de pi entre ventanas genómicas (100 kb)",
       subtitle = paste0("Ventanas con al menos ", min_sitios_ventana,
                         " sitios; rombo blanco: pi de la población"),
       x = NULL, y = expression(pi ~ "por sitio en la ventana")) +
  theme_minimal() +
  theme(legend.position = "none")

ggsave(file.path(dir_out, "04_Pi_ventanas_pixy.png"), g_ventanas, width = 8, height = 6, dpi = 300)

# ==============================================================================
# 3. TABLA RESUMEN PARA LA DISCUSIÓN
# ==============================================================================
resumen_het <- het_pop %>%
  group_by(Poblacion) %>%
  summarize(n_individuos = n(),
            Ho_promedio  = mean(Ho, na.rm = TRUE),
            He_promedio  = mean(He, na.rm = TRUE),
            FIS_promedio = mean(F,  na.rm = TRUE),
            .groups = "drop")

F_global_prom <- F_comparacion %>%
  filter(Calculo == "4 poblaciones juntas") %>%
  group_by(Poblacion) %>%
  summarize(F_global_promedio = mean(F, na.rm = TRUE), .groups = "drop")

tabla_diversidad <- resumen_het %>%
  left_join(F_global_prom, by = "Poblacion") %>%
  left_join(resumen_pixy, by = "Poblacion") %>%
  mutate(across(c(Ho_promedio, He_promedio, FIS_promedio, F_global_promedio), ~ round(.x, 4)),
         Pi_sitio = signif(Pi_sitio, 3))

cat("\n==================== RESUMEN DE DIVERSIDAD ====================\n")
print(as.data.frame(tabla_diversidad))

write.csv(tabla_diversidad, file.path(dir_out, "Tabla_Diversidad_Orestias.csv"), row.names = FALSE)

cat("\n¡Proceso completado! Gráficos y tabla en:", dir_out, "\n")

# ------------------------------------------------------------------------------
# PARA PENSAR
# ------------------------------------------------------------------------------
# 1. ¿Cuánto cambia F entre el cálculo por población y el global? ¿Por qué?
# 2. ¿Ho y He son parecidas dentro de cada población? ¿Qué indicaría Ho << He?
# 3. ¿Coincide el orden de las poblaciones en Ho y en pi? (Usa la proporción de
#    SNPs polimórficos de cada especie que contaste en la sección 1c de la guía.)
# 4. ¿Qué población tiene más SNPs monomórficos? ¿Cómo se relaciona con su historia?
