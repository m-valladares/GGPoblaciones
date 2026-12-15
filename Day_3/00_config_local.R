# ==============================================================================
# CONFIGURACIÓN COMÚN PARA LOS SCRIPTS R DEL DÍA 3 (Orestias)
# ==============================================================================
# Este archivo NO se corre solo: lo cargan los demás scripts con source().
# Para que funcione, el directorio de trabajo debe ser la carpeta Day03_local/
# (Session > Set Working Directory > To Source File Location).
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. PAQUETES
# ------------------------------------------------------------------------------
paquetes <- c("tidyverse")
faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan) > 0) {
  stop("Falta instalar: install.packages(c(",
       paste0('"', faltan, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages(library(tidyverse))

if (packageVersion("ggplot2") < "3.4.0") {
  warning("Tienes ggplot2 < 3.4.0. Actualízalo con install.packages('ggplot2'): ",
          "los scripts usan el argumento 'linewidth'.")
}

# ------------------------------------------------------------------------------
# 2. RUTAS (relativas a Day03_local/)
# ------------------------------------------------------------------------------
dir_datos <- "datos"
dir_diag  <- file.path(dir_datos, "01_diagnostico")
dir_div   <- file.path(dir_datos, "03_diversidad")
dir_estr  <- file.path(dir_datos, "04_estructura")
dir_figs  <- "figuras"

archivo_meta <- file.path(dir_datos, "metadatos_orestias.csv")

if (!dir.exists(dir_datos)) {
  stop("No encuentro la carpeta 'datos/'. Revisa que el directorio de trabajo sea ",
       "Day03_local/ (directorio actual: ", getwd(), ")")
}

# Crea una subcarpeta de figuras para cada etapa y devuelve su ruta
carpeta_figuras <- function(etapa) {
  ruta <- file.path(dir_figs, etapa)
  dir.create(ruta, recursive = TRUE, showWarnings = FALSE)
  ruta
}

# Detiene el script con un mensaje claro si falta algún archivo
exigir_archivos <- function(archivos) {
  no_estan <- archivos[!file.exists(archivos)]
  if (length(no_estan) > 0) {
    stop("No encuentro estos archivos (¿los descargaste del clúster a la carpeta correcta?):\n  ",
         paste(no_estan, collapse = "\n  "))
  }
  invisible(TRUE)
}

# ------------------------------------------------------------------------------
# 3. POBLACIONES: nombres, etiquetas y colores (los mismos en todos los gráficos)
# ------------------------------------------------------------------------------
pob_niveles   <- c("Ascotan", "Carcote", "Chungara", "Lauca")
pob_etiquetas <- c(Ascotan = "Ascotán", Carcote = "Carcote",
                   Chungara = "Chungará", Lauca = "Lauca")
pob_colores   <- c(Ascotan = "#E41A1C", Carcote = "#377EB8",
                   Chungara = "#4DAF4A", Lauca = "#984EA3")

escala_color_pob <- scale_color_manual(values = pob_colores, labels = pob_etiquetas,
                                       name = "Población")
escala_fill_pob  <- scale_fill_manual(values = pob_colores, labels = pob_etiquetas,
                                      name = "Población")
etiquetar_pob    <- as_labeller(pob_etiquetas)

# ------------------------------------------------------------------------------
# 4. METADATOS
# ------------------------------------------------------------------------------
leer_metadatos <- function() {
  exigir_archivos(archivo_meta)
  meta <- read.csv(archivo_meta, stringsAsFactors = FALSE)
  if (!all(c("INDV", "Poblacion") %in% names(meta))) {
    stop("metadatos_orestias.csv debe tener las columnas 'INDV' y 'Poblacion'.")
  }
  desconocidas <- setdiff(unique(meta$Poblacion), pob_niveles)
  if (length(desconocidas) > 0) {
    warning("Poblaciones en los metadatos que no están en pob_niveles: ",
            paste(desconocidas, collapse = ", "),
            ". Revisa tildes y mayúsculas (se esperan: ",
            paste(pob_niveles, collapse = ", "), ").")
  }
  meta$Poblacion <- factor(meta$Poblacion, levels = pob_niveles)
  meta
}

# Avisa si hay individuos de un resultado que no aparecen en los metadatos
revisar_cruce <- function(ids, meta, etapa) {
  sin_meta <- setdiff(ids, meta$INDV)
  if (length(sin_meta) > 0) {
    warning(sprintf("%s: %d individuo(s) sin metadatos (se excluyen de los gráficos): %s",
                    etapa, length(sin_meta), paste(head(sin_meta, 5), collapse = ", ")))
  } else {
    message(sprintf("%s: los %d individuos tienen metadatos.", etapa, length(ids)))
  }
}
