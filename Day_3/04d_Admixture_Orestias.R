# ==============================================================================
# 04d. ESTRUCTURA GENÉTICA EN ORESTIAS: ADMIXTURE
# ==============================================================================
# Entrada: datos/04_estructura/orestias_admix.fam y carpetas admix_seed*/
#          (cada una con log_K*.out y orestias_admix.K.Q)
# Salida:  figuras/04_estructura/
# Antes de correr: Session > Set Working Directory > To Source File Location
# ==============================================================================

source("00_config_local.R")
dir_out <- carpeta_figuras("04_estructura")

archivo_fam <- file.path(dir_estr, "orestias_admix.fam")
exigir_archivos(archivo_fam)

# ==============================================================================
# 1. CV ERROR Y LOG-VEROSIMILITUD DE TODAS LAS CORRIDAS
# ==============================================================================
archivos_log <- list.files(dir_estr, pattern = "^log_K[0-9]+\\.out$",
                           recursive = TRUE, full.names = TRUE)
if (length(archivos_log) == 0) {
  stop("No encontré archivos log_K*.out dentro de ", dir_estr,
       ". ¿Descargaste las carpetas admix_seed*/ completas?")
}

# Extrae K, semilla, CV error y log-verosimilitud final de un log de ADMIXTURE
leer_log_admixture <- function(archivo) {
  lineas <- readLines(archivo)
  cv  <- lineas[grepl("CV error", lineas)]
  ll  <- lineas[grepl("^Loglikelihood:", lineas)]
  tibble(
    archivo = archivo,
    carpeta = basename(dirname(archivo)),
    semilla = as.integer(str_extract(basename(dirname(archivo)), "[0-9]+$")),
    K       = as.integer(str_extract(cv, "(?<=K=)[0-9]+")),
    CV_error = as.numeric(str_extract(cv, "[0-9.]+$")),
    LogLik  = if (length(ll) > 0) as.numeric(str_extract(tail(ll, 1), "-?[0-9.]+$")) else NA_real_
  )
}

cv_data <- map_dfr(archivos_log, leer_log_admixture) %>% arrange(K, semilla)

cat("CV error y log-verosimilitud por K y semilla:\n")
print(cv_data %>% select(K, semilla, CV_error, LogLik))

# --- Gráfico del CV error (cada punto es una semilla; la línea une los promedios) ---
cv_prom <- cv_data %>% group_by(K) %>% summarize(CV_error = mean(CV_error), .groups = "drop")

g_cv <- ggplot(cv_data, aes(x = K, y = CV_error)) +
  geom_line(data = cv_prom, color = "darkblue", linewidth = 1) +
  geom_point(color = "red", size = 3, alpha = 0.6,
             position = position_jitter(width = 0.05, height = 0)) +
  scale_x_continuous(breaks = sort(unique(cv_data$K))) +
  labs(title = "Validación cruzada (CV error)",
       subtitle = "Cada punto es una semilla; el K óptimo es el que minimiza el error",
       x = "Número de poblaciones ancestrales (K)", y = "CV error") +
  theme_bw()

print(g_cv)
ggsave(file.path(dir_out, "CV_Error_Admixture.png"), g_cv, width = 8, height = 5, dpi = 300)

K_min_cv <- cv_prom$K[which.min(cv_prom$CV_error)]
cat("\nK con menor CV error promedio:", K_min_cv, "\n")

# ==============================================================================
# 2. ELEGIR K Y LA MEJOR RÉPLICA
# ==============================================================================
# Por defecto usamos el K con menor CV error. Puedes cambiarlo a mano, por
# ejemplo: K_elegido <- 3
K_elegido <- K_min_cv

# Para cada K usamos la semilla con mayor log-verosimilitud (el mejor óptimo)
mejor_replica <- cv_data %>%
  group_by(K) %>%
  slice_max(LogLik, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(archivo_Q = file.path(dirname(archivo), paste0("orestias_admix.", K, ".Q")))

exigir_archivos(mejor_replica$archivo_Q)

# ==============================================================================
# 3. PREPARAR LOS DATOS DE ANCESTRÍA
# ==============================================================================
fam_data <- read.table(archivo_fam)
# Si el VCF se exportó con PLINK 2 sin "id-paste=iid", los nombres quedan
# duplicados ("ASC02_ASC02"). Si es así, nos quedamos con la primera mitad ("ASC02").
fam_data$V2 <- sub("^(.+)_\\1$", "\\1", fam_data$V2)
meta <- leer_metadatos()
revisar_cruce(fam_data$V2, meta, "ADMIXTURE")

leer_Q <- function(archivo_Q, K) {
  q <- read.table(archivo_Q)
  names(q) <- paste0("Cluster", seq_len(ncol(q)))
  q %>%
    mutate(INDV = fam_data$V2, K = K) %>%
    pivot_longer(starts_with("Cluster"), names_to = "Cluster", values_to = "Proporcion")
}

q_todos <- map2_dfr(mejor_replica$archivo_Q, mejor_replica$K, leer_Q) %>%
  inner_join(meta, by = "INDV")

# Ordenamos a los individuos dentro de cada población según su cluster
# mayoritario en el K elegido, para que el barplot sea más fácil de leer.
orden_ind <- q_todos %>%
  filter(K == K_elegido) %>%
  group_by(INDV) %>%
  mutate(Cluster_max = Cluster[which.max(Proporcion)],
         Prop_max = max(Proporcion)) %>%
  ungroup() %>%
  distinct(INDV, Poblacion, Cluster_max, Prop_max) %>%
  arrange(Poblacion, Cluster_max, desc(Prop_max)) %>%
  pull(INDV)

q_todos <- q_todos %>% mutate(INDV = factor(INDV, levels = orden_ind))

# ==============================================================================
# 4. BARPLOT PARA EL K ELEGIDO
# ==============================================================================
# Los colores de los clusters son arbitrarios: "Cluster1" con K=3 no tiene por
# qué corresponder a "Cluster1" con K=4.

g_admix <- q_todos %>%
  filter(K == K_elegido) %>%
  ggplot(aes(x = INDV, y = Proporcion, fill = Cluster)) +
  geom_col(width = 1) +
  facet_grid(~ Poblacion, scales = "free_x", space = "free_x", labeller = etiquetar_pob) +
  scale_fill_brewer(palette = "Set1") +
  scale_y_continuous(expand = c(0, 0)) +
  labs(title = paste0("Ancestría estimada con ADMIXTURE (K = ", K_elegido, ")"),
       subtitle = "Poblaciones de Orestias; cada barra es un individuo",
       x = "Individuos", y = "Proporción de ancestría") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.spacing = unit(0.2, "lines"),
        strip.background = element_rect(fill = "gray95", color = NA),
        strip.text = element_text(face = "bold"),
        legend.position = "none")

print(g_admix)
ggsave(file.path(dir_out, paste0("Orestias_Admixture_K", K_elegido, ".png")),
       g_admix, width = 10, height = 5, dpi = 300)

# ==============================================================================
# 5. BARPLOTS PARA TODOS LOS K (estructura jerárquica)
# ==============================================================================
g_admix_todos <- q_todos %>%
  mutate(K_etiqueta = paste0("K = ", K)) %>%
  ggplot(aes(x = INDV, y = Proporcion, fill = Cluster)) +
  geom_col(width = 1) +
  facet_grid(K_etiqueta ~ Poblacion, scales = "free_x", space = "free_x",
             labeller = labeller(Poblacion = pob_etiquetas)) +
  scale_fill_brewer(palette = "Set1") +
  scale_y_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1)) +
  labs(title = "Ancestría con ADMIXTURE para distintos valores de K",
       subtitle = "Mejor réplica (mayor log-verosimilitud) para cada K",
       x = "Individuos", y = "Proporción de ancestría") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.spacing = unit(0.2, "lines"),
        strip.background = element_rect(fill = "gray95", color = NA),
        strip.text = element_text(face = "bold"),
        legend.position = "none")

ggsave(file.path(dir_out, "Orestias_Admixture_todos_K.png"),
       g_admix_todos, width = 10, height = 2 + 1.6 * n_distinct(q_todos$K), dpi = 300)

cat("Análisis de ADMIXTURE completado. Gráficos en:", dir_out, "\n")

# ------------------------------------------------------------------------------
# PARA PENSAR
# ------------------------------------------------------------------------------
# 1. ¿Las tres semillas dan el mismo CV error para cada K? Si no, ¿qué significa?
# 2. ¿Qué poblaciones comparten color con K = 2 y K = 3? ¿Cuándo se separan
#    Lauca y Chungará?
# 3. ¿Hay individuos con ancestría mezclada? ¿Es mezcla real o falta de
#    resolución del modelo?
