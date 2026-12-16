# ==============================================================================
# 04c. ESTRUCTURA GENÉTICA EN ORESTIAS: ANÁLISIS DE COMPONENTES PRINCIPALES
# ==============================================================================
# Entrada: datos/04_estructura/orestias_pca_results.eigenvec / .eigenval
# Salida:  figuras/04_estructura/
# Antes de correr: Session > Set Working Directory > To Source File Location
# ==============================================================================

source("00_config_local.R")
dir_out <- carpeta_figuras("04_estructura")

archivo_vec <- file.path(dir_estr, "orestias_pca_results.eigenvec")
archivo_val <- file.path(dir_estr, "orestias_pca_results.eigenval")
exigir_archivos(c(archivo_vec, archivo_val))

# ==============================================================================
# 1. CARGA DE DATOS
# ==============================================================================

# PLINK2 escribe un encabezado que empieza con "#FID". Con comment.char = ""
# evitamos que R lo trate como comentario y lo leemos como nombres de columna.
pca_data <- read.table(archivo_vec, header = TRUE, comment.char = "", check.names = FALSE)
names(pca_data)[1] <- "FID"
pca_data <- rename(pca_data, INDV = IID)
# Si el VCF se exportó con PLINK 2 sin "id-paste=iid", los nombres quedan
# duplicados ("ASC02_ASC02"). Si es así, nos quedamos con la primera mitad.
pca_data$INDV <- sub("^(.+)_\\1$", "\\1", pca_data$INDV)

n_pcs <- sum(grepl("^PC", names(pca_data)))
cat("PCs en el archivo:", n_pcs, "\n")

# Unir coordenadas con metadatos (con --double-id, IID es el nombre de la muestra)
meta <- leer_metadatos()
revisar_cruce(pca_data$INDV, meta, "PCA")
pca_final <- inner_join(pca_data, meta, by = "INDV")

# ==============================================================================
# 2. VARIANZA EXPLICADA
# ==============================================================================
# La varianza genética total es la suma de TODOS los autovalores. Con n peces
# hay como máximo n - 1 PCs. Si se calcularon todos (--pca 59 con 60 peces),
# autovalor / suma(autovalores) es el % de la varianza total. Si se calcularon
# menos (por ejemplo, --pca 10), es solo el % ENTRE LOS PCs CALCULADOS, que
# sobrestima el % real; en ese caso el rótulo lo aclara.

evals <- read.table(archivo_val, header = FALSE)$V1
var_pct <- round(100 * evals / sum(evals), 1)
todos_los_pcs <- length(evals) >= nrow(pca_data) - 1
if (todos_los_pcs) {
  etiqueta_pc <- function(k) paste0("PC", k, " (", var_pct[k], "% de la varianza)")
} else {
  warning("Solo hay ", length(evals), " autovalores: el % es entre esos PCs, no de la varianza total. ",
          "Usa --pca ", nrow(pca_data) - 1, " en PLINK para obtener el % real.")
  etiqueta_pc <- function(k) paste0("PC", k, " (", var_pct[k], "% de los ", length(evals), " PCs)")
}
cat("% de la varianza de los primeros 5 PCs:", head(var_pct, 5), "\n")

# --- Gráfico 0: autovalores (scree plot), primeros 10 PCs ---
n_scree <- min(10, length(evals))
g_scree <- tibble(PC = seq_len(n_scree), Autovalor = evals[seq_len(n_scree)]) %>%
  ggplot(aes(x = factor(PC), y = Autovalor)) +
  geom_col(fill = "grey40") +
  labs(title = "Autovalores de los primeros PCs",
       subtitle = "¿Cuántos PCs se separan claramente del resto?",
       x = "PC", y = "Autovalor") +
  theme_bw()

ggsave(file.path(dir_out, "PCA_autovalores.png"), g_scree, width = 7, height = 4, dpi = 300)

# ==============================================================================
# 3. VISUALIZACIÓN: PC1 vs PC2
# ==============================================================================
grafico_pca <- function(x, y, titulo, subtitulo = NULL) {
  ggplot(pca_final, aes(x = .data[[paste0("PC", x)]], y = .data[[paste0("PC", y)]],
                        color = Poblacion)) +
    geom_point(size = 4, alpha = 0.8) +
    escala_color_pob +
    labs(title = titulo, subtitle = subtitulo, x = etiqueta_pc(x), y = etiqueta_pc(y)) +
    theme_bw() +
    theme(panel.grid.minor = element_blank(),
          legend.position = "right",
          plot.title = element_text(face = "bold", size = 14))
}

g_pc12 <- grafico_pca(1, 2, "PCA: estructura genética de Orestias")
print(g_pc12)
ggsave(file.path(dir_out, "PCA_Orestias_PC1_PC2.png"), g_pc12, width = 8, height = 6, dpi = 300)

# ==============================================================================
# 4. ESTRUCTURA FINA: PC2 vs PC3
# ==============================================================================
# A veces el PC1 es tan fuerte (separa cuencas) que oculta diferencias menores.
# Al graficar PC2 vs PC3 "hacemos zoom" en la relación entre poblaciones que se
# veían juntas en el primer gráfico.

g_pc23 <- grafico_pca(2, 3, "PCA: estructura fina de Orestias", "Componentes 2 y 3")
print(g_pc23)
ggsave(file.path(dir_out, "PCA_Orestias_PC2_PC3.png"), g_pc23, width = 8, height = 6, dpi = 300)

cat("Análisis de PCA completado. Gráficos en:", dir_out, "\n")

# ------------------------------------------------------------------------------
# PARA PENSAR
# ------------------------------------------------------------------------------
# 1. ¿Qué poblaciones separa el PC1? ¿Y el PC2? ¿Y el PC3?
# 2. ¿Hay individuos que caigan fuera de su grupo? ¿Qué podría explicarlo
#    (error de etiquetado, migrante, contaminación, mucho missing data)?
# 3. ¿Por qué hay que calcular todos los PCs (59) para obtener el % real de la
#    varianza de cada PC? ¿Qué pasaría si solo calculáramos 10?
