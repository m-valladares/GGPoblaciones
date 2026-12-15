# Práctico: Análisis de Densidad de SNPs (*SNP Density*)

El análisis de densidad de polimorfismos de nucleótido único (**SNP density**) permite visualizar cómo se distribuye la variación genética a lo largo de los cromosomas. Esto es fundamental en genómica evolutiva y de poblaciones para identificar regiones conservadas (como centrómeros o zonas bajo selección purificadora) frente a regiones hipervariables (como zonas de recombinación activa o genes de respuesta inmune/adaptativa).

> 💡 **Principio metodológico clave:** 
> Para calcular la densidad de SNPs se deben filtrar únicamente **errores técnicos** (baja calidad de secuenciación, profundidad extrema por posibles duplicaciones y exceso de *missing data*), pero **nunca se filtran procesos evolutivos** (como el desequilibrio de ligamiento/LD o las variantes raras mediante MAF). Si elimináramos variantes raras, subestimaríamos artificialmente la diversidad real del genoma.

---

## 1. Ubicación de los datos

Los datos con los que trabajaremos se encuentran preprocesados en formato VCF comprimido (`.vcf.gz`) en el servidor:

* **Directorio:** `/home/courses/student23/01snpdensity`
* **Archivo:** `dataset_practico.vcf.gz`

---

## 2. Preparación del entorno en el clúster (Bash)

### Paso 2.1: Solicitar recursos de cómputo
En un clúster de alto rendimiento (HPC), nunca debemos ejecutar análisis pesados en el nodo de inicio (*login node*). Solicitamos un nodo de cómputo interactivo asignando memoria y tiempo específicos *(si ya tienes una sesión activa, salta este comando)*:

```bash
srun -p mi100 --reservation=mi100_genom --pty --mem=2G -n 1 -c 1 --time=00:30:00 /bin/bash
```

### Paso 2.2: Cargar los módulos bioinformáticos
Activamos `vcftools` y `bcftools`, dos herramientas estándar de la industria para manipular y extraer estadísticas de archivos de variantes genéticas:

```bash
module load vcftools bcftools
```

---

## 3. Cálculo de densidad de SNPs paso a paso

A continuación, ejecutaremos cada comando por separado para inspeccionar el archivo y calcular la densidad de variantes.

### Paso 3.1: Verificar las muestras contenidas en el VCF
Antes de correr cualquier análisis, es una buena práctica confirmar los nombres exactos de los individuos o taxones incluidos en las columnas del archivo VCF.

```bash
bcftools query -l /home/courses/student23/01snpdensity/dataset_practico.vcf.gz
```
* **¿Qué hace?** El parámetro `-l` (*list*) extrae únicamente los encabezados de las muestras sin tener que leer millones de líneas de variantes. Veremos que contiene a *Nothofagus* y *Quercus*.

---

### Paso 3.2: Calcular densidad de SNPs para *Nothofagus*
Calcularemos cuántos SNPs existen en ventanas genómicas consecutivas de 250 kilobases (250,000 pb) exclusivamente para *Nothofagus*.

```bash
vcftools --gzvcf /home/courses/student23/01snpdensity/dataset_practico.vcf.gz \
  --indv Nothofagus \
  --non-ref-ac-any 1 \
  --SNPdensity 250000 \
  --out Nothofagus
```
* **Desglose de parámetros importantes:**
  * `--indv Nothofagus`: Filtra el análisis para evaluar únicamente a esta muestra.
  * `--non-ref-ac-any 1`: **¡Paso crítico!** Al extraer un solo individuo de un VCF multi-muestra, muchos sitios pueden resultar homocigotos para el genoma de referencia (`0/0`). Este filtro exige que exista al menos 1 alelo alternativo (`1`), asegurando que contemos solo sitios verdaderamente polimórficos/divergentes en esta muestra.
  * `--SNPdensity 250000`: Divide cada cromosoma en bloques (ventanas) de 250 kb y cuenta el número de variantes y la tasa de SNPs por kilobase.

---

### Paso 3.3: Calcular densidad de SNPs para *Quercus* (Outgroup)
Repetimos exactamente el mismo procedimiento para *Quercus*. Comparar nuestro grupo de estudio contra un grupo externo (*outgroup*) nos permite distinguir si un patrón de alta o baja densidad de SNPs es exclusivo de *Nothofagus* o es una característica estructural conservada en toda la familia/orden (ej. estructura centromérica).

```bash
vcftools --gzvcf /home/courses/student23/01snpdensity/dataset_practico.vcf.gz \
  --indv Quercus \
  --non-ref-ac-any 1 \
  --SNPdensity 250000 \
  --out Quercus
```

---

### Paso 3.4: Inspeccionar los archivos de salida
`vcftools` genera archivos con extensión `.snpden`. Revisemos las primeras 5 líneas de cada resultado para verificar que el cálculo se realizó correctamente:

```bash
head -n 5 Nothofagus.snpden
```

```bash
head -n 5 Quercus.snpden
```
* **Estructura de la tabla resultante:** Verás 4 columnas: `CHROM` (cromosoma), `BIN_START` (posición inicial de la ventana en pb), `SNP_COUNT` (total de SNPs en esa ventana) y `VARIANTS/KB` (densidad normalizada por kilobase).

---

## 4. Visualización comparativa en RStudio

### Paso 4.1: Descargar los resultados al computador local
Abre una terminal en tu **computador local** (no en el servidor) y descarga las tablas generadas utilizando `scp` *(recuerda reemplazar `XX` por tu número de usuario y ajustar la ruta de tu carpeta)*:

```bash
scp -P 4603 studentXX@leftraru.nlhpc.cl:~/nombre_carpeta_practico/*.snpden ./
```

### Paso 4.2: Generar mapa de calor (*Heatmap*) cromosómico en R
Ejecuta el siguiente script en RStudio para construir una visualización comparativa lado a lado:

```r
library(ggplot2)
library(dplyr)

# 1. Cargar los resultados de ambos géneros y etiquetarlos
df_notho <- read.table("Nothofagus.snpden", header = TRUE) %>%
  mutate(Especie = "Nothofagus")

df_quercus <- read.table("Quercus.snpden", header = TRUE) %>%
  mutate(Especie = "Quercus (Outgroup)")

# 2. Unir ambos datasets en una sola tabla para graficar juntos
df_total <- bind_rows(df_notho, df_quercus)

# 3. Definir el tope de la escala común (percentil 98)
# ¿Por qué el percentil 98? En genómica suelen existir ventanas extremas (outliers) 
# con altísima densidad que "aplastarían" la escala de colores, haciendo que el resto 
# del genoma se vea plano. Acotar al percentil 98 resalta los patrones reales.
tope_escala <- quantile(df_total$VARIANTS.KB, 0.98, na.rm = TRUE)

# 4. Generar gráfico comparativo lado a lado con la misma escala de color
p_comparativo <- ggplot(df_total, aes(x = BIN_START / 1e6, y = CHROM, fill = VARIANTS.KB)) +
  geom_tile(height = 0.7) +
  facet_wrap(~ Especie, ncol = 2) +
  scale_fill_viridis_c(
    option = "turbo",
    limits = c(0, tope_escala),
    oob = scales::squish, # Comprime los valores superiores al percentil 98 al color máximo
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

# 5. Guardar el gráfico en alta resolución (300 dpi)
ggsave("comparacion_Nothofagus_vs_Quercus.png", plot = p_comparativo, width = 12, height = 6, dpi = 300)
```

---

## 5. Revisar el gráfico generado (`.png`)

Una vez ejecutado el script, puedes visualizar el mapa de calor cromosómico de dos formas:

* **Opción 1 (Desde terminal local, si corriste R en el servidor):** Descarga la imagen a tu computador para abrirla con tu visor de imágenes:
  ```bash
  scp -P 4603 studentXX@leftraru.nlhpc.cl:~/nombre_carpeta_practico/*.png ./
  ```
* **Opción 2 (En RStudio local o VS Code):** Busca el archivo `comparacion_Nothofagus_vs_Quercus.png` en tu carpeta de trabajo y haz doble clic sobre él para inspeccionarlo.
