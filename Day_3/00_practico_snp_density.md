# Práctico: SNP Density

> **Nota metodológica:** Para calcular la densidad de SNPs (*SNP density*) se filtran errores técnicos (calidad, profundidad extrema y *missing data*), pero **nunca** se filtran procesos evolutivos (ni desequilibrio de ligamiento ni frecuencias alélicas).

---

## 1. Ubicación de los datos

* **Directorio:** `/home/courses/student23/01snpdensity`
* **Archivo:** `dataset_practico.vcf.gz`

---

## 2. Preparación del entorno en el clúster (Bash)

### Solicitar recursos y cargar módulos
*(Si ya tienes una sesión interactiva activa, puedes saltar el paso de `srun`).*

```bash
# Solicitar recursos en el clúster
srun -p mi100 --reservation=mi100_genom --pty --mem=2G -n 1 -c 1 --time=00:30:00 /bin/bash

# Cargar los módulos necesarios
module load vcftools bcftools
```

### Inspección y cálculo de densidad de SNPs

```bash
# 1. Verificar qué muestras contiene el archivo VCF
bcftools query -l /home/courses/student23/01snpdensity/dataset_practico.vcf.gz

# 2. Calcular densidad de SNPs (ventanas de 250 kb) para Nothofagus
vcftools --gzvcf /home/courses/student23/01snpdensity/dataset_practico.vcf.gz \
  --indv Nothofagus \
  --non-ref-ac-any 1 \
  --SNPdensity 250000 \
  --out Nothofagus

# 3. Calcular densidad de SNPs (ventanas de 250 kb) para Quercus
vcftools --gzvcf /home/courses/student23/01snpdensity/dataset_practico.vcf.gz \
  --indv Quercus \
  --non-ref-ac-any 1 \
  --SNPdensity 250000 \
  --out Quercus

# 4. Revisar las primeras líneas de los archivos de salida
head -n 5 Nothofagus.snpden
head -n 5 Quercus.snpden
```

---

## 3. Visualización en RStudio

### Descargar los resultados al computador local
Ejecuta este comando desde una terminal en tu **computador local** (reemplazando `XX` y la ruta según corresponda):

```bash
scp -P 4603 studentXX@leftraru.nlhpc.cl:~/nombre_carpeta_practico/*.snpden ./
```

### Generar gráfico comparativo en R

```r
library(ggplot2)
library(dplyr)

# 1. Cargar los resultados de ambos géneros
df_notho <- read.table("Nothofagus.snpden", header = TRUE) %>%
  mutate(Especie = "Nothofagus")

df_quercus <- read.table("Quercus.snpden", header = TRUE) %>%
  mutate(Especie = "Quercus (Outgroup)")

# 2. Unir ambos datasets en una sola tabla
df_total <- bind_rows(df_notho, df_quercus)

# 3. Definir el tope de la escala común (percentil 98)
tope_escala <- quantile(df_total$VARIANTS.KB, 0.98, na.rm = TRUE)

# 4. Generar gráfico comparativo lado a lado con la misma escala de color
p_comparativo <- ggplot(df_total, aes(x = BIN_START / 1e6, y = CHROM, fill = VARIANTS.KB)) +
  geom_tile(height = 0.7) +
  facet_wrap(~ Especie, ncol = 2) +
  scale_fill_viridis_c(
    option = "turbo",
    limits = c(0, tope_escala),
    oob = scales::squish,
    name = "SNPs / kb"
  ) +
  theme_minimal() +
  labs(
    title = "Comparación de Densidad Genómica de SNPs (Ventanas de 250 kb)",
    x = "Posición Genómica (Mb)",
    y = "Cromosoma"
  ) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold"),
    strip.text = element_text(face = "bold", size = 12)
  )

# 5. Guardar resultado
ggsave("comparacion_Nothofagus_vs_Quercus.png", plot = p_comparativo, width = 12, height = 6, dpi = 300)
```

---

## 4. Revisar el gráfico generado (`.png`)

* **Opción 1 (Terminal local):** Descargar la imagen a tu computador para abrirla con tu visualizador predeterminado:
  ```bash
  scp -P 4603 studentXX@leftraru.nlhpc.cl:~/nombre_carpeta_practico/*.png ./
  ```
* **Opción 2 (VS Code):** Si estás conectado mediante Visual Studio Code, simplemente haz doble clic sobre el archivo `comparacion_Nothofagus_vs_Quercus.png` en el explorador de archivos.