# Guía de Práctico: Análisis de Redundancia (RDA y pRDA) para Detección de Adaptación Local

**Dataset:** *Nothofagus pumilio* (lenga) — Gradiente latitudinal (`n = 35` individuos, 12 localidades de Norte a Sur, ~15,000 SNPs)

**Ambiente:** Clúster Leftraru (`/home/courses/student23/04_rda`)

**Duración estimada de ejecución:** < 1 minuto

---

## 1. Fundamentos Teóricos: PCA vs. RDA vs. pRDA

Cuando estudiamos cómo el ambiente moldea la variación genética a lo largo de un paisaje (Genómica del Paisaje o *Landscape Genomics*), nos enfrentamos a un gran desafío: **la colinealidad entre el clima y la historia demográfica**. En especies distribuidas a lo largo de un gradiente latitudinal (como *Nothofagus pumilio* desde Lircay hasta Puerto Williams), la temperatura cambia de norte a sur, pero la historia de migración, deriva génica y cuellos de botella post-glaciales también lo hace.

Para separar estos efectos usamos tres herramientas multivariadas complementarias:

### A. PCA (*Principal Component Analysis*) — Ordenación No Restringida
* **¿Qué hace?** Resume la mayor cantidad de varianza posible en la matriz genética ($G$) sin usar ninguna variable ambiental.
* **¿Para qué sirve?** Para visualizar la **estructura poblacional neutra** (linajes, aislamiento por distancia, barreras geográficas).
* **Limitación:** No prueba asociaciones con el ambiente; solo describe el patrón genético global.

### B. RDA (*Redundancy Analysis*) — Ordenación Restringida (Panel A)
* **¿Qué hace?** Es una extensión multivariada de la regresión lineal múltiple seguida de un PCA. Modela la matriz de genotipos ($G$) en función de una matriz de variables ambientales ($X$):
  $$G \sim \text{MAT} + \text{TS} + \text{Tmin} + \text{MAP} + \text{PS}$$
* **¿Qué representa el espacio RDA?** Los ejes `RDA1` y `RDA2` son **combinaciones lineales de las variables climáticas** que mejor explican la variación genética.
* **¿Cuándo usarlo y cuál es su riesgo?** Es útil para explorar el gradiente total, pero **confunde adaptación local con demografía**. Si una población del norte y una del sur difieren tanto en clima como en historia evolutiva, el RDA simple asignará erróneamente muchos SNPs neutros (diferenciados solo por deriva) como si estuvieran bajo selección.

### C. pRDA (*Partial Redundancy Analysis*) — Ordenación Parcial (Panel B)
* **¿Qué hace?** Incorpora una matriz de covariables ($W$, en nuestro caso los primeros componentes principales `PC1 + PC2` de la estructura poblacional) para **remover estadísticamente su efecto** antes de evaluar la asociación con el clima:
  $$G \sim \text{MAT} + \text{TS} + \text{Tmin} + \text{MAP} + \text{PS} + \text{Condition}(\text{PC1} + \text{PC2})$$
* **¿Por qué y cuándo correrlo?** **Siempre que exista estructura poblacional** en los datos (casi siempre en poblaciones naturales). El pRDA aísla la variación genética explicada *únicamente* por el ambiente, de forma independiente a la divergencia histórica Norte–Sur.

| Análisis | Tipo | Ecuación conceptual | ¿Controla por demografía? | Interpretación principal |
| :--- | :--- | :--- | :--- | :--- |
| **PCA** | No restringido | $G$ | N/A | Estructura poblacional y linajes neutros |
| **RDA** | Restringido | $G \sim X_{\text{clima}}$ | No | Asociación clima + historia demográfica (riesgo de falsos positivos) |
| **pRDA** | Restringido parcial | $G \sim X_{\text{clima}} + \text{Condition}(W_{\text{PCs}})$ | **Sí** | Adaptación local independiente de la estructura neutra |

---

## 2. Selección de Variables Ambientales y Colinealidad

En el RDA, incluir muchas variables ambientales altamente correlacionadas (por ejemplo, temperatura media anual `BIO1`, temperatura máxima `BIO5` y temperatura mínima `BIO6`) genera **multicolinealidad**, lo que inestabiliza los coeficientes del modelo y hace difícil interpretar los vectores (flechas) del triplot.

* **Regla estándar:** Evaluar la correlación de Pearson ($|r|$) entre variables y conservar un conjunto ecológicamente relevante y no redundante ($|r| < 0.75$ o $\text{VIF} < 10$).
* **Variables usadas en este práctico (WorldClim):**
  * **`MAT` (`BIO1`):** Temperatura media anual (*Mean Annual Temperature*).
  * **`TS` (`BIO4`):** Estacionalidad de la temperatura (*Temperature Seasonality*).
  * **`Tmin` (`BIO6`):** Temperatura mínima del mes más frío (*Min. Temp. Coldest Month*).
  * **`MAP` (`BIO12`):** Precipitación media anual (*Mean Annual Precipitation*).
  * **`PS` (`BIO15`):** Estacionalidad de la precipitación (*Precipitation Seasonality*).
* **Estandarización (`scale()`):** Antes de correr el RDA/pRDA, todas las variables climáticas y los `PCs` se estandarizan (media = 0, desviación estándar = 1) porque están en unidades distintas (°C vs. mm).

---

## 3. Archivos Necesarios y Cómo se Ven por Dentro

Para replicar este análisis con tus propios datos, necesitas **3 archivos básicos**:

### 1. Matriz de genotipos (`latitudinal_15k.raw.gz`)
Se genera desde un archivo `.vcf` o binario de `PLINK` usando `--recode A`. Codifica cada SNP como el número de copias del alelo alternativo (`0`, `1`, `2`, o `NA` si falta el dato).

*Las primeras 6 columnas son metadatos de PLINK y desde la columna 7 en adelante están los SNPs:*
```text
FID  IID          PAT MAT SEX PHENOTYPE  Lm001:12345_A  Lm001:67890_G  Lm002:11223_T ...
0    Npu_LIR_01   0   0   0   -9         0              1              2
0    Npu_LIR_02   0   0   0   -9         0              2              2
0    Npu_CHI_01   0   0   0   -9         1              1              NA
```

> **Nota:** `vegan::rda()` no acepta valores `NA`. Por eso en el script imputamos los `NA` puntuales reemplazándolos por la media alélica de cada SNP. Para este práctico submuestreamos a ~15,000 SNPs (`--thin-count 15000`) para que corra en pocos segundos.

### 2. Tabla de variables bioclimáticas (`bioclim_12locs.csv`)
Contiene el identificador de cada población (`Pop`) y los valores ambientales extraídos para cada sitio.
```text
Pop,BIO1,BIO4,BIO6,BIO12,BIO15
LIR,12.1,512.3,2.4,650,78.5
CHI,10.8,480.1,1.2,1100,65.2
VIL,9.5,410.7,0.5,1850,48.1
...
```

### 3. Coordenadas del PCA neutro (`latitudinal_clean.eigenvec`)
Generado previamente con `plink --pca`. Contiene las coordenadas `PC1`, `PC2`, `PC3`... para cada individuo, que actúan como proxy de la estructura poblacional.
```text
0  Npu_LIR_01  -0.2145  0.0432  -0.0112  ...
0  Npu_LIR_02  -0.2089  0.0410  -0.0098  ...
0  Npu_CHI_01  -0.1873  0.0285   0.0154  ...
```

## 4. Cómo Ejecutar el Práctico en Leftraru

1. **Crea tu propia carpeta de trabajo y copia los archivos desde `student23`:**

```bash
mkdir -p ~/04_rda
cd ~/04_rda
cp /home/courses/student23/04_rda/* .
```

2. **Activa el ambiente conda compartido:**

```bash
module load miniconda3
source $(conda info --base)/etc/profile.d/conda.sh
conda activate /home/courses/student23/.conda/envs/rda
```

3. **Corre el script principal para generar los triplots comparativos (demora menos de 1 minuto):**

```bash
time Rscript plot_rda_prda_15k.R
```

4. **Corre el script para generar la tabla de partición de varianza:**

```bash
time Rscript make_varpart_table.R
```

5. **Revisa los archivos generados:**

```bash
ls -lh Figure2_RDA_vs_pRDA_Latitudinal35_Pastel.* candidate_snps_pRDA_PC1_PC2.tsv varpart_summary_15k.tsv
```

## 5. Script 1: Triplots Comparativos RDA vs. pRDA (`plot_rda_prda_15k.R`)

```r
library(vegan)
library(ggplot2)
library(grid)

# ==============================================================================
# 1. CARGAR DATOS Y METADATOS (n = 35 individuos x ~15,000 SNPs)
# ==============================================================================
# Usamos gzip -dc dentro de data.table::fread() para leer el archivo comprimido
# muy rápido y sin depender de paquetes adicionales como R.utils.
raw_dt <- data.table::fread(cmd = "gzip -dc latitudinal_15k.raw.gz", data.table = FALSE)
iids   <- raw_dt$IID
G_mat  <- as.matrix(raw_dt[, -(1:6)])   # Quitamos las 6 columnas de metadata de PLINK
rownames(G_mat) <- iids

# Imputación de datos faltantes (NAs) con la media alélica por columna (SNP)
col_means <- colMeans(G_mat, na.rm = TRUE)
na_idx    <- which(is.na(G_mat), arr.ind = TRUE)
if (nrow(na_idx) > 0) G_mat[na_idx] <- col_means[na_idx[, 2]]

# Eliminamos SNPs monomórficos (desviación estándar = 0), que no aportan varianza
G_mat <- G_mat[, apply(G_mat, 2, sd) > 0]

# Orden latitudinal de las 12 localidades (Norte -> Sur)
locations <- data.frame(
  Pop = c("LIR", "CHI", "VIL", "PUY", "CHA", "TRE", "LAV", "COY", "PPT", "VOH", "PTN", "PTW"),
  lat = c(-35.59, -36.905479, -39.380930, -40.786326, -41.25809, -43.07397,
          -44.266694, -45.516257, -46.646077, -48.469514, -51.684244, -55.052330),
  stringsAsFactors = FALSE
)

# Cargar PCs de estructura poblacional neutra
evec <- read.table("latitudinal_clean.eigenvec", header = FALSE, stringsAsFactors = FALSE)
colnames(evec)[1:5] <- c("FID", "IID", "PC1", "PC2", "PC3")

# Unir metadatos preservando el ORDEN EXACTO de las filas de G_mat
meta <- data.frame(IID = iids, Pop = sub("^Npu_([A-Z]+).*", "\\1", iids), stringsAsFactors = FALSE)
meta <- merge(meta, locations, by = "Pop", all.x = TRUE, sort = FALSE)
meta <- merge(meta, evec[, c("IID", "PC1", "PC2", "PC3")], by = "IID", sort = FALSE)
meta <- meta[match(iids, meta$IID), ]

# Cargar variables bioclimáticas y renombrar a siglas ecológicas
bioclim <- read.csv("bioclim_12locs.csv", stringsAsFactors = FALSE)
env_df  <- merge(meta[, c("IID", "Pop")], bioclim, by = "Pop", sort = FALSE)
env_df  <- env_df[match(iids, env_df$IID), ]

env_raw <- env_df[, c("BIO1", "BIO4", "BIO6", "BIO12", "BIO15")]
colnames(env_raw) <- c("MAT", "TS", "Tmin", "MAP", "PS")

# Estandarizar predictores ambientales y covariables (media = 0, sd = 1)
X_env <- as.data.frame(scale(env_raw))
rownames(X_env) <- iids
dat_all <- cbind(X_env, scale(meta[, c("PC1", "PC2", "PC3")]))

# ==============================================================================
# 2. AJUSTAR RDA SIMPLE (A) Y pRDA CONDICIONADO POR PC1 + PC2 (B)
# ==============================================================================
rda_simple <- rda(G_mat ~ MAT + TS + Tmin + MAP + PS, data = dat_all)
prda_cond  <- rda(G_mat ~ MAT + TS + Tmin + MAP + PS + Condition(PC1 + PC2), data = dat_all)

# ==============================================================================
# 3. DETECCIÓN DE SNPs CANDIDATOS (OUTLIERS +/- 3 SD EN RDA1 o RDA2)
# ==============================================================================
ld_prda <- scores(prda_cond, choices = c(1, 2), display = "species", scaling = 0)
out1 <- which(abs(ld_prda[, 1] - mean(ld_prda[, 1])) > 3 * sd(ld_prda[, 1]))
out2 <- which(abs(ld_prda[, 2] - mean(ld_prda[, 2])) > 3 * sd(ld_prda[, 2]))
cand_names_b <- rownames(ld_prda)[sort(unique(c(out1, out2)))]

cor_env_b  <- cor(G_mat[, cand_names_b, drop = FALSE], X_env)
top_pred_b <- colnames(cor_env_b)[apply(abs(cor_env_b), 1, which.max)]
max_cor_b  <- apply(abs(cor_env_b), 1, max)

clean_id <- sub("_[ACGT0-9]+$", "", cand_names_b)
parts    <- strsplit(clean_id, ":")
cand_df_b <- data.frame(
  SNP_ID = clean_id,
  CHR = sapply(parts, `[`, 1),
  POS = as.numeric(sapply(parts, `[`, 2)),
  RDA1_loading = ld_prda[cand_names_b, 1],
  RDA2_loading = ld_prda[cand_names_b, 2],
  Top_Predictor = top_pred_b,
  Abs_Correlation = round(max_cor_b, 4),
  stringsAsFactors = FALSE
)
write.table(cand_df_b, "candidate_snps_pRDA_PC1_PC2.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("SNPs candidatos guardados en candidate_snps_pRDA_PC1_PC2.tsv:", nrow(cand_df_b), "\n")

# ==============================================================================
# 4. PALETAS DE COLORES Y FUNCIÓN DE TRIPLOT
# ==============================================================================
pal_pops <- hcl.colors(length(locations$Pop), palette = "YlGnBu", rev = TRUE)
names(pal_pops) <- locations$Pop

pal_vars <- c(
  "MAT"  = "#f4a582",
  "TS"   = "#cab2d6",
  "Tmin" = "#fdbf6f",
  "MAP"  = "#80b1d3",
  "PS"   = "#8dd3c7"
)

labels_vars <- c(
  "MAT"  = "MAT (Mean Annual Temp.)",
  "TS"   = "TS (Temp. Seasonality)",
  "Tmin" = "Tmin (Min. Temp. Coldest Month)",
  "MAP"  = "MAP (Mean Annual Precip.)",
  "PS"   = "PS (Precip. Seasonality)"
)

make_triplot <- function(mod, title_txt, subtitle_txt, show_legend = TRUE) {
  eig <- mod$CCA$eig
  pve <- round((eig / sum(eig)) * 100, 1)

  ld <- scores(mod, choices = c(1, 2), display = "species", scaling = 0)
  out1 <- which(abs(ld[, 1] - mean(ld[, 1])) > 3 * sd(ld[, 1]))
  out2 <- which(abs(ld[, 2] - mean(ld[, 2])) > 3 * sd(ld[, 2]))
  cand_names <- rownames(ld)[sort(unique(c(out1, out2)))]

  cor_env  <- cor(G_mat[, cand_names, drop = FALSE], X_env)
  top_pred <- colnames(cor_env)[apply(abs(cor_env), 1, which.max)]

  # scaling = 2 preserva las correlaciones entre variables y la posición relativa de sitios
  site_sc <- as.data.frame(scores(mod, choices = c(1, 2), display = "sites", scaling = 2))
  site_sc$Pop <- factor(meta$Pop, levels = locations$Pop)

  snp_sc <- as.data.frame(scores(mod, choices = c(1, 2), display = "species", scaling = 2))
  snp_mult <- max(abs(site_sc[, 1:2])) / max(abs(snp_sc[, 1:2])) * 0.72
  snp_sc$RDA1 <- snp_sc$RDA1 * snp_mult
  snp_sc$RDA2 <- snp_sc$RDA2 * snp_mult

  snp_sc$Status <- ifelse(rownames(snp_sc) %in% cand_names, "Candidate", "Neutral")
  snp_sc$Predictor <- "Neutral"
  snp_sc$Predictor[match(cand_names, rownames(snp_sc))] <- top_pred
  snp_sc$Predictor <- factor(snp_sc$Predictor, levels = names(pal_vars))

  bp_sc <- as.data.frame(scores(mod, choices = c(1, 2), display = "bp", scaling = 2))
  bp_sc$Var <- rownames(bp_sc)
  bp_mult <- max(abs(site_sc[, 1:2])) / max(abs(bp_sc[, 1:2])) * 0.88
  bp_sc$Xend <- bp_sc$RDA1 * bp_mult
  bp_sc$Yend <- bp_sc$RDA2 * bp_mult
  bp_sc$Xlbl <- bp_sc$Xend * 1.13
  bp_sc$Ylbl <- bp_sc$Yend * 1.13 + ifelse(bp_sc$Var == "PS", -0.8, 0)

  ggplot() +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey85") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey85") +
    geom_point(data = snp_sc[snp_sc$Status == "Neutral", ],
               aes(x = RDA1, y = RDA2), color = "grey88", size = 0.5, alpha = 0.35) +
    geom_point(data = snp_sc[snp_sc$Status == "Candidate", ],
               aes(x = RDA1, y = RDA2, color = Predictor), size = 1.8, alpha = 0.88) +
    geom_point(data = site_sc, aes(x = RDA1, y = RDA2, fill = Pop),
               shape = 21, size = 4.5, color = "#212529", stroke = 0.55) +
    geom_segment(data = bp_sc, aes(x = 0, y = 0, xend = Xend, yend = Yend),
                 arrow = arrow(length = unit(0.22, "cm")), color = "#1F2937", linewidth = 0.75) +
    geom_text(data = bp_sc, aes(x = Xlbl, y = Ylbl, label = Var),
              fontface = "bold", size = 3.7, color = "#1F2937") +
    scale_fill_manual(values = pal_pops, name = "Locality\n(North → South)",
                      guide = guide_legend(override.aes = list(shape = 21, size = 3.6))) +
    scale_color_manual(values = pal_vars, labels = labels_vars, name = "Candidate SNP predictor",
                       guide = guide_legend(override.aes = list(size = 3.2, alpha = 1))) +
    labs(
      title = title_txt,
      subtitle = subtitle_txt,
      x = paste0("RDA1 (", pve[1], "% constrained variance)"),
      y = paste0("RDA2 (", pve[2], "% constrained variance)")
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 11.5),
      plot.subtitle = element_text(size = 9.5, color = "grey30"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      legend.position = if (show_legend) "right" else "none",
      legend.key.height = unit(0.45, "cm"),
      legend.text = element_text(size = 8.5),
      legend.title = element_text(size = 9, face = "bold")
    )
}

# ==============================================================================
# 5. EXPORTAR FIGURA COMPARATIVA (PANEL A vs PANEL B)
# ==============================================================================
pA <- make_triplot(rda_simple,
                   "A. Unconstrained Climate RDA (n = 35)",
                   "Captures full latitudinal climatic gradient (collinear with demographic history)",
                   show_legend = FALSE)

pB <- make_triplot(prda_cond,
                   "B. Partial RDA: Condition(PC1 + PC2)",
                   "Isolates local climatic adaptation independent of North-South lineage divergence",
                   show_legend = TRUE)

png("Figure2_RDA_vs_pRDA_Latitudinal35_Pastel.png", width = 16.5, height = 7.2, units = "in", res = 300)
grid.newpage()
pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(1.0, 1.32), "null"))))
print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pB, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
dev.off()

cat("¡Listo! Se generó Figure2_RDA_vs_pRDA_Latitudinal35_Pastel.png\n")
```

---

## 6. Script 2: Tabla de Partición de Varianza (`make_varpart_table.R`)

El triplot muestra visualmente cómo cambian las poblaciones y los vectores, pero para **cuantificar exactamente** cuánto de la varianza genética total corresponde al clima, cuánto a la estructura poblacional neutra, cuánto a la geografía y cuánto está confundido (colineal), usamos la función `vegan::varpart()` y exportamos una tabla resumen en `.tsv`.

```r
library(vegan)

# 1. Cargar matriz de genotipos (mismo formato que en el script de triplots)
raw_dt <- data.table::fread(cmd = "gzip -dc latitudinal_15k.raw.gz", data.table = FALSE)
iids   <- raw_dt$IID
G_mat  <- as.matrix(raw_dt[, -(1:6)])
rownames(G_mat) <- iids

col_means <- colMeans(G_mat, na.rm = TRUE)
na_idx    <- which(is.na(G_mat), arr.ind = TRUE)
if (nrow(na_idx) > 0) G_mat[na_idx] <- col_means[na_idx[, 2]]
G_mat <- G_mat[, apply(G_mat, 2, sd) > 0]

# 2. Cargar metadatos de coordenadas (lat/lon) y estructura poblacional (PC1 + PC2)
locations <- data.frame(
  Pop = c("LIR", "CHI", "VIL", "PUY", "CHA", "TRE", "LAV", "COY", "PPT", "VOH", "PTN", "PTW"),
  lat = c(-35.59, -36.905479, -39.380930, -40.786326, -41.25809, -43.07397,
          -44.266694, -45.516257, -46.646077, -48.469514, -51.684244, -55.052330),
  lon = c(-70.937, -71.406834, -71.970685, -72.192679, -71.29002, -71.57148,
          -71.825232, -72.044089, -72.689887, -72.555054, -72.422136, -67.630405),
  stringsAsFactors = FALSE
)

evec <- read.table("latitudinal_clean.eigenvec", header = FALSE, stringsAsFactors = FALSE)
colnames(evec)[1:5] <- c("FID", "IID", "PC1", "PC2", "PC3")

meta <- data.frame(IID = iids, Pop = sub("^Npu_([A-Z]+).*", "\\1", iids), stringsAsFactors = FALSE)
meta <- merge(meta, locations, by = "Pop", all.x = TRUE, sort = FALSE)
meta <- merge(meta, evec[, c("IID", "PC1", "PC2", "PC3")], by = "IID", sort = FALSE)
meta <- meta[match(iids, meta$IID), ]

# 3. Cargar y estandarizar las tres matrices explicativas
bioclim <- read.csv("bioclim_12locs.csv", stringsAsFactors = FALSE)
env_df  <- merge(meta[, c("IID", "Pop")], bioclim, by = "Pop", sort = FALSE)
env_df  <- env_df[match(iids, env_df$IID), ]

X_env    <- as.data.frame(scale(env_df[, c("BIO1", "BIO4", "BIO6", "BIO12", "BIO15")]))
W_struct <- as.data.frame(scale(meta[, c("PC1", "PC2")]))
W_geo    <- as.data.frame(scale(meta[, c("lat", "lon")]))

# 4. Partición de varianza con Adjusted R2
vp <- varpart(G_mat, X_env, W_struct, W_geo)

# Nota: en vegan 2.7 la columna se llama "Adj.R.square" (sin 'd' final)
comb <- vp$part$fract[, "Adj.R.square", drop = FALSE]
ind  <- vp$part$indfract[, "Adj.R.square", drop = FALSE]

tabla_vp <- data.frame(
  Tipo = c(rep("Combined (RDA)", 6), rep("Individual (pRDA)", 3), "Confounded", "Unexplained"),
  Modelo = c(
    "Env", "Struct (PC1+PC2)", "Geo (Lat+Lon)",
    "Env + Struct", "Env + Geo", "Struct + Geo",
    "Env | Struct+Geo", "Struct | Env+Geo", "Geo | Env+Struct",
    "Total confounded", "Residuals (Unexplained)"
  ),
  Adj_R2 = round(c(
    comb[1:6, 1],
    ind[1:3, 1],
    sum(ind[4:7, 1]),
    ind[8, 1]
  ), 4),
  stringsAsFactors = FALSE
)

write.table(tabla_vp, "varpart_summary_15k.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(tabla_vp, row.names = FALSE)
```

---

## 7. Resultados Esperados e Interpretación

### A. Figura Comparativa (`Figure2_RDA_vs_pRDA_Latitudinal35_Pastel.png`)

1. **¿Qué pasó con las localidades al pasar del Panel A al Panel B?**
   * En el **Panel A (RDA simple)**, los individuos de las poblaciones del norte (`LIR`, `CHI`), centro (`VIL`–`COY`) y sur (`VOH`, `PTN`, `PTW`) están fuertemente separados siguiendo el gradiente latitudinal. `RDA1` captura el `34%` de la varianza restringida.
   * En el **Panel B (pRDA con `Condition(PC1 + PC2)`)**, al descontar la divergencia genética Norte–Sur, la varianza de `RDA1` baja al `22.1%` y las poblaciones ya no se ordenan estrictamente por latitud: ahora la dispersión refleja diferencias climáticas locales.
2. **¿Cómo leer los vectores (flechas)?**
   * La **longitud** de una flecha indica la fuerza de su relación con la variación genética.
   * El **ángulo** entre dos flechas indica su correlación: ángulos agudos = correlación positiva; ángulos rectos ($\sim 90^\circ$) = independientes; ángulos obtusos ($\sim 180^\circ$) = correlación negativa.
3. **¿Cómo leer los puntos de colores (SNPs candidatos)?**
   * Los puntos **grises** en el centro son SNPs neutros (o con efecto débil).
   * Los puntos **coloreados** en la periferia son outliers ubicados a más de $\pm 3\ \text{SD}$ en `RDA1` o `RDA2`, coloreados según la variable climática con la que tienen mayor correlación.
   * Todos estos SNPs candidatos quedan guardados con su cromosoma y posición en `candidate_snps_pRDA_PC1_PC2.tsv` para posteriores análisis de anotación funcional.

### B. Tabla de Partición de Varianza (`varpart_summary_15k.tsv`)

| Tipo | Modelo | `Adj_R2` | Interpretación |
| :--- | :--- | :---: | :--- |
| **Combined (RDA)** | `Env` | `0.0439` | Clima solo (sin restar estructura ni geografía): 4.39% |
| **Combined (RDA)** | `Struct (PC1+PC2)` | `0.0438` | Estructura neutra sola: 4.38% |
| **Combined (RDA)** | `Geo (Lat+Lon)` | `0.0320` | Geografía sola: 3.20% |
| **Combined (RDA)** | `Env + Struct` | `0.0561` | Clima + Estructura combinados: 5.61% |
| **Combined (RDA)** | `Env + Geo` | `0.0512` | Clima + Geografía combinados: 5.12% |
| **Combined (RDA)** | `Struct + Geo` | `0.0513` | Estructura + Geografía combinados: 5.13% |
| **Individual (pRDA)** | `Env \| Struct+Geo` | `0.0074` | **Efecto puro del clima** (0.74%) |
| **Individual (pRDA)** | `Struct \| Env+Geo` | `0.0075` | **Efecto puro de la estructura neutra** (0.75%) |
| **Individual (pRDA)** | `Geo \| Env+Struct` | `0.0025` | **Efecto puro de la geografía** (0.25%) |
| **Confounded** | `Total confounded` | `0.0413` | **Fracción colineal / inseparable** (4.13%) |
| **Unexplained** | `Residuals (Unexplained)` | `0.9413` | Varianza no explicada por el modelo (94.13%) |

#### Cómo leer esta tabla en clase:
* **La barra vertical `|` significa *"controlando por"***: los modelos `Combined (RDA)` no restan covariables, mientras que los `Individual (pRDA)` miden la contribución **pura** de cada factor después de descontar los otros dos.
* **Varianza explicada total:** El modelo completo explica el **`5.87%`** (`1 - 0.9413`) de la varianza genómica total en los 15,000 SNPs. Que el `94.13%` quede sin explicar es normal cuando se analiza un subconjunto mayoritariamente neutro de todo el genoma.
* **El peso de la colinealidad (`Total confounded = 0.0413`):** De ese `5.87%` explicado, aproximadamente el **70%** (`0.0413 / 0.0587`) está compartido simultáneamente entre clima, estructura poblacional y geografía. Solo el `0.74%` es inequívocamente climático (`Env | Struct+Geo`).
* **Mensaje central:** Si solo corremos un RDA simple (`Env = 4.39%`), podríamos sobreestimar el efecto del clima. El pRDA y la tabla de partición de varianza nos obligan a ser transparentes sobre cuánta señal es inseparable de la historia demográfica Norte–Sur.
