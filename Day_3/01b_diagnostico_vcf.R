# ==============================================================================
# 01b. DIAGNÓSTICO DE CALIDAD DEL VCF (Orestias)
# ==============================================================================
# Entrada: archivos de stats_full/ (guía 01a) en datos/01_diagnostico/
#          y datos/metadatos_orestias.csv
# Salida:  gráficos en figuras/01_diagnostico/ y umbrales sugeridos en consola
# Antes de correr: Session > Set Working Directory > To Source File Location
# ==============================================================================

source("00_config_local.R")
dir_out <- carpeta_figuras("01_diagnostico")

# ==============================================================================
# 1. CARGAR DATOS
# ==============================================================================
prefijo <- file.path(dir_diag, "Orestias_full")
extensiones <- c(".lqual", ".ldepth.mean", ".lmiss", ".imiss", ".idepth", ".het")
exigir_archivos(paste0(prefijo, extensiones))

leer_vcftools <- function(ext, columnas) {
  read_tsv(paste0(prefijo, ext), col_names = columnas, skip = 1,
           show_col_types = FALSE, na = c("", "NA", "nan", "-nan"))
}

var_qual  <- leer_vcftools(".lqual",       c("chr", "pos", "qual"))
var_depth <- leer_vcftools(".ldepth.mean", c("chr", "pos", "mean_depth", "var_depth"))
var_miss  <- leer_vcftools(".lmiss",       c("chr", "pos", "nchr", "nfiltered", "nmiss", "fmiss"))
ind_miss  <- leer_vcftools(".imiss",       c("ind", "ndata", "nfiltered", "nmiss", "fmiss"))
ind_depth <- leer_vcftools(".idepth",      c("ind", "nsites", "depth"))
ind_het   <- leer_vcftools(".het",         c("ind", "o_hom", "e_hom", "nsites", "F"))

cat("Sitios en el VCF crudo:", nrow(var_qual), "\n")
cat("Individuos en el VCF crudo:", nrow(ind_miss), "\n")

# ==============================================================================
# 2. CALIDAD DE LOS SITIOS (QUAL)
# ==============================================================================
# Un umbral estándar es Q30 (probabilidad de error de 1 en 1000, es decir,
# 99.9% de confianza en que el sitio es variante).
# Usamos escala logarítmica porque QUAL abarca varios órdenes de magnitud.

p1 <- var_qual %>%
  filter(qual > 0) %>%
  ggplot(aes(qual)) +
  geom_density(fill = "dodgerblue", alpha = 0.5) +
  geom_vline(xintercept = 30, color = "red", linetype = "dashed") +
  scale_x_log10() +
  theme_classic() +
  labs(title = "Calidad Phred por sitio",
       subtitle = "Línea roja: QUAL = 30 (escala logarítmica)",
       x = "Calidad (QUAL)", y = "Densidad")

ggsave(file.path(dir_out, "1_calidad_sitios.png"), p1, width = 7, height = 5)

cat("\nProporción de sitios con QUAL >= 30:",
    round(mean(var_qual$qual >= 30, na.rm = TRUE), 3), "\n")

# ==============================================================================
# 3. DATOS FALTANTES POR SITIO (Missingness)
# ==============================================================================
# OJO con la lógica de vcftools:
#   --max-missing 0.5  conserva sitios con genotipo en AL MENOS el 50% de los individuos,
#   es decir, sitios con F_MISS <= 0.5.  (--max-missing 0.9 -> F_MISS <= 0.1)

# Eje y en raíz cuadrada: así se ven a la vez los muchos sitios huérfanos
# (F_MISS cerca de 1) y los pocos sitios compartidos (F_MISS cerca de 0).
n_compartidos <- sum(var_miss$fmiss <= 0.5, na.rm = TRUE)
n_huerfanos   <- sum(var_miss$fmiss >  0.5, na.rm = TRUE)

p3 <- ggplot(var_miss, aes(fmiss)) +
  geom_histogram(fill = "firebrick", alpha = 0.7, binwidth = 0.02, boundary = 0) +
  geom_vline(xintercept = 0.5, color = "blue", linetype = "dotted") +
  annotate("text", x = 0.25, y = Inf, vjust = 1.5,
           label = paste0("F_MISS <= 0.5:\n", format(n_compartidos, big.mark = "."), " sitios")) +
  annotate("text", x = 0.75, y = Inf, vjust = 1.5,
           label = paste0("F_MISS > 0.5:\n", format(n_huerfanos, big.mark = "."), " sitios")) +
  scale_y_sqrt() +
  theme_classic() +
  labs(title = "Datos faltantes por sitio",
       subtitle = "Eje y en raíz cuadrada. La línea azul marca un 50% de datos faltantes",
       x = "Proporción de datos faltantes (F_MISS)", y = "Número de sitios")

ggsave(file.path(dir_out, "3_missing_sitios.png"), p3, width = 7, height = 5)

# ¿Cuántos sitios sobrevivirían con distintos valores de --max-missing?
tabla_missing <- tibble(max_missing_vcftools = c(0.25, 0.5, 0.75, 0.9)) %>%
  mutate(F_MISS_maximo = 1 - max_missing_vcftools,
         sitios_conservados = map_int(F_MISS_maximo, ~ sum(var_miss$fmiss <= .x, na.rm = TRUE)),
         porcentaje_del_VCF = round(100 * sitios_conservados / nrow(var_miss), 1))

cat("\nSitios conservados según --max-missing (solo este filtro):\n")
print(tabla_missing)

# ==============================================================================
# 4. PROFUNDIDAD MEDIA POR SITIO
# ==============================================================================
# Comparamos dos distribuciones:
#   (a) todos los sitios del VCF crudo (inflada en ceros: muchos sitios huérfanos)
#   (b) solo los sitios con genotipo en >= 50% de los individuos
#       -> estos son los que sobreviven al filtrado, y su distribución es la que
#          sirve para elegir --max-meanDP

# El VCF crudo puede tener dos registros en una misma posición (por ejemplo, un
# SNP y un indel). Dejamos uno por posición para que el cruce sea uno a uno.
depth_miss <- inner_join(distinct(var_depth, chr, pos, .keep_all = TRUE),
                         distinct(var_miss,  chr, pos, .keep_all = TRUE),
                         by = c("chr", "pos"))
depth_compartidos <- filter(depth_miss, fmiss <= 0.5)

cat("\n--- Profundidad media: TODOS los sitios ---\n")
print(summary(var_depth$mean_depth))
q_todos <- quantile(var_depth$mean_depth, probs = c(0.05, 0.95), na.rm = TRUE)
print(q_todos)

cat("\n--- Profundidad media: sitios con F_MISS <= 0.5 ---\n")
print(summary(depth_compartidos$mean_depth))
q_comp <- quantile(depth_compartidos$mean_depth, probs = c(0.05, 0.95), na.rm = TRUE)
print(q_comp)

# coord_cartesian() hace zoom SIN eliminar datos (xlim() sí los elimina y
# cambia la forma de la densidad).
# Dos paneles, cada uno con su propia escala vertical: si se dibujan juntos,
# el pico de sitios huérfanos (profundidad ~0) aplasta a los sitios compartidos.
niveles_conj <- c("Todos los sitios", "Sitios con F_MISS <= 0.5")
p2 <- bind_rows(
  var_depth %>% transmute(mean_depth, Conjunto = niveles_conj[1]),
  depth_compartidos %>% transmute(mean_depth, Conjunto = niveles_conj[2])
) %>%
  mutate(Conjunto = factor(Conjunto, levels = niveles_conj)) %>%
  ggplot(aes(mean_depth, fill = Conjunto)) +
  geom_histogram(binwidth = 1, boundary = 0, alpha = 0.8) +
  geom_vline(data = tibble(Conjunto = factor(niveles_conj[2], levels = niveles_conj),
                           corte = q_comp[2]),
             aes(xintercept = corte), linetype = "dashed") +
  facet_wrap(~ Conjunto, ncol = 1, scales = "free_y") +
  coord_cartesian(xlim = c(0, 100)) +
  scale_fill_manual(values = c("grey60", "springgreen4")) +
  theme_classic() +
  labs(title = "Profundidad media por sitio",
       subtitle = paste0("Línea punteada: cuantil 95% de los sitios compartidos (",
                         round(q_comp[2], 1), "x)"),
       x = "Profundidad media (mean depth)", y = "Número de sitios") +
  theme(legend.position = "none")

ggsave(file.path(dir_out, "2_profundidad_sitios.png"), p2, width = 8, height = 7)

# ==============================================================================
# 5. DATOS FALTANTES Y PROFUNDIDAD POR INDIVIDUO
# ==============================================================================
p4 <- ggplot(ind_miss, aes(fmiss)) +
  geom_histogram(fill = "orange", color = "black", bins = 20) +
  theme_classic() +
  labs(title = "Datos faltantes por individuo (VCF crudo)",
       x = "Proporción de datos faltantes", y = "Número de peces")

ggsave(file.path(dir_out, "4_missing_individuos.png"), p4, width = 7, height = 5)

# vcftools --depth promedia sobre TODOS los sitios, incluidos los huérfanos
# (profundidad 0 para ese pez), así que el valor sale muy bajo. Si existe el
# cálculo en sitios compartidos (guía 01a), lo mostramos al lado.
archivo_depth_comp <- file.path(dir_diag, "Orestias_compartidos.idepth")
depth_ind_todo <- ind_depth %>% transmute(ind, depth, Conjunto = "Todos los sitios")
if (file.exists(archivo_depth_comp)) {
  ind_depth_comp <- read_tsv(archivo_depth_comp, col_names = c("ind", "nsites", "depth"),
                             skip = 1, show_col_types = FALSE)
  depth_ind_todo <- bind_rows(depth_ind_todo,
                              ind_depth_comp %>% transmute(ind, depth, Conjunto = "Sitios con F_MISS <= 0.5"))
} else {
  message("No está Orestias_compartidos.idepth: se grafica solo la profundidad sobre todos los sitios.")
}
depth_ind_todo <- depth_ind_todo %>%
  mutate(Conjunto = factor(Conjunto, levels = c("Todos los sitios", "Sitios con F_MISS <= 0.5"))) %>%
  left_join(leer_metadatos(), by = c("ind" = "INDV"))

p5 <- ggplot(depth_ind_todo, aes(x = Poblacion, y = depth, color = Poblacion)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.8) +
  facet_wrap(~ Conjunto, scales = "free_y") +
  escala_color_pob +
  scale_x_discrete(labels = pob_etiquetas) +
  theme_classic() +
  labs(title = "Profundidad media por individuo",
       subtitle = "Cada punto es un pez. Izquierda: promedio sobre todo el VCF crudo; derecha: solo sitios compartidos",
       x = NULL, y = "Profundidad media (lecturas por sitio)") +
  theme(legend.position = "none")

ggsave(file.path(dir_out, "5_profundidad_individuos.png"), p5, width = 10, height = 5)

cat("\nPeces con mayor profundidad (sitios compartidos si está disponible):\n")
conjunto_ref <- tail(levels(droplevels(depth_ind_todo$Conjunto)), 1)
print(depth_ind_todo %>% filter(Conjunto == conjunto_ref) %>%
        arrange(desc(depth)) %>% select(ind, Poblacion, depth) %>% head(5))

cat("\nLos 5 individuos con más datos faltantes:\n")
print(ind_miss %>% arrange(desc(fmiss)) %>% select(ind, fmiss) %>% head(5))

# ==============================================================================
# 6. ¿LOS DATOS FALTANTES AFECTAN LA HETEROCIGOSIDAD?
# ==============================================================================
# En RADseq, los individuos con menos lecturas tienden a tener más genotipos
# faltantes Y más heterocigotos mal llamados como homocigotos.
# Si vemos una relación positiva entre F y F_MISS, es una señal de que el
# filtrado por profundidad de genotipo (--minDP) es necesario.

meta <- leer_metadatos()
revisar_cruce(ind_het$ind, meta, "Diagnóstico (.het)")

het_miss <- ind_het %>%
  inner_join(ind_miss %>% select(ind, fmiss), by = "ind") %>%
  inner_join(ind_depth %>% select(ind, depth), by = "ind") %>%
  inner_join(meta, by = c("ind" = "INDV"))

p6 <- ggplot(het_miss, aes(fmiss, F, color = Poblacion)) +
  geom_point(size = 3, alpha = 0.8) +
  escala_color_pob +
  theme_classic() +
  labs(title = "Coeficiente F individual vs. datos faltantes (VCF crudo)",
       subtitle = "F calculado con las cuatro poblaciones juntas: úsalo solo como control de calidad",
       x = "Proporción de datos faltantes", y = "F (vcftools --het)")

ggsave(file.path(dir_out, "6_F_vs_missing.png"), p6, width = 8, height = 5)

cat("\nCorrelación (Spearman) entre F y F_MISS:",
    round(cor(het_miss$F, het_miss$fmiss, method = "spearman", use = "complete.obs"), 2), "\n")

# ==============================================================================
# 7. RESUMEN DE UMBRALES SUGERIDOS
# ==============================================================================
cat("\n==================== UMBRALES SUGERIDOS ====================\n")
cat("--minQ        30\n")
cat("--minDP       3 a 5 (profundidad mínima por genotipo)\n")
cat("--max-missing 0.5   (conserva", tabla_missing$sitios_conservados[2], "sitios por sí solo)\n")
cat("--max-meanDP  ~", ceiling(q_comp[2]), "(cuantil 95% de los sitios compartidos)\n")
cat("=============================================================\n")
cat("Gráficos guardados en:", dir_out, "\n")

# ------------------------------------------------------------------------------
# PARA PENSAR
# ------------------------------------------------------------------------------
# 1. ¿Por qué la mediana de profundidad de TODOS los sitios es casi cero?
# 2. ¿Cuánto cambia el cuantil 95% de profundidad cuando miras solo los sitios
#    compartidos? ¿Cuál usarías para --max-meanDP?
# 3. ¿Hay individuos que se alejen claramente del resto en missing o profundidad?
#    ¿Por qué la profundidad por individuo es tan distinta en los dos paneles del gráfico 5?
# 4. En el gráfico 6, ¿los puntos se agrupan por datos faltantes o por población?
#    ¿Qué te dice eso sobre lo que mide este F calculado con las cuatro
#    poblaciones juntas? (Lo retomamos en la guía 03: efecto Wahlund.)
# 5. En el gráfico 3, ¿hay muchos sitios con F_MISS entre 0.2 y 0.8? ¿Cuánto
#    cambiaría el número de sitios si usaras --max-missing 0.3 o 0.7 en vez de 0.5?
