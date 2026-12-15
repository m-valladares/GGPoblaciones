# Práctico: Densidad Genómica de SNPs (*SNP Density*)

> **Nota metodológica fundamental:**  
> Para calcular la **densidad de SNPs** se filtran exclusivamente los **errores técnicos** (calidad de mapeo/llamado, profundidad extrema y *missing data*), pero **nunca se filtran procesos evolutivos** (ni ligamiento/LD ni frecuencias alélicas mínimas/MAF). Eliminar variantes raras o ligadas distorsionaría la verdadera tasa de mutación y diversidad acumulada a lo largo del genoma.

---

## 1. Preparación del espacio de trabajo y recursos

### Paso 1: Crear la carpeta de trabajo
Para mantener ordenados los archivos que generaremos hoy, crea un directorio dedicado para este práctico y entra en él:

```bash
mkdir -p ~/day03/snpdensity
cd ~/day03/snpdensity
```

### Paso 2: Solicitar recursos en el clúster (Slurm)
Nunca ejecutamos análisis bioinformáticos en el nodo de inicio (`leftraru`). Primero solicitamos una sesión interactiva en un nodo de cómputo *(si ya tienes una sesión activa en un nodo de cómputo, salta este paso)*:

```bash
srun -p mi100 --reservation=mi100_genom --pty --mem=2G -n 1 -c 1 --time=00:30:00 /bin/bash
```
*(Verifica que el nombre del nodo en tu prompt cambie desde `leftraruX` al nodo asignado).*

### Paso 3: Activar el ambiente Conda del práctico (`snpden`)
Para evitar problemas de compatibilidad de arquitectura entre nodos del clúster, utilizaremos un ambiente Conda preconfigurado que ya contiene `vcftools` y `bcftools` listos para usar. Ejecuta estos tres comandos en orden:

```bash
module load miniconda3
source $(conda info --base)/etc/profile.d/conda.sh
conda activate /home/courses/student23/.conda/envs/snpden
```
* **¿Qué deberías ver?** El prefijo `(snpden)` al inicio de tu línea de comandos.

> **¿Cómo se creó este ambiente? (Solo referencia — NO ejecutar en clase)**  
> Para quienes deseen replicar este entorno en sus propios servidores en el futuro, el ambiente `snpden` se construyó usando exclusivamente canales abiertos de Bioconda y Conda-Forge (`--override-channels`) para evitar conflictos con los canales comerciales por defecto de Anaconda:
> ```bash
> conda create -n snpden --override-channels -c conda-forge -c bioconda vcftools bcftools -y
> ```
> *En esta sesión **no** debes correr este comando, ya que el ambiente está instalado y compartido en `/home/courses/student23/.conda/envs/snpden`.*

---

## 2. Exploración del archivo VCF

Los datos de partida para este práctico se encuentran alojados en `/home/courses/student23/01snpdensity/dataset_practico.vcf.gz`. Antes de realizar cualquier cálculo, inspeccionamos qué individuos o taxones están incluidos dentro del archivo VCF comprimido.

### Paso 1: Verificar las muestras del VCF
Utilizamos `bcftools query -l` para listar los identificadores de las muestras (*samples*) presentes en el encabezado del archivo:

```bash
bcftools query -l /home/courses/student23/01snpdensity/dataset_practico.vcf.gz
```
* **¿Qué deberías ver?** El listado de muestras disponibles (`Nothofagus` y `Quercus`), cuyos nombres exactos usaremos en los siguientes comandos.

---

## 3. Cálculo de densidad de SNPs por ventanas genómicas

Calcularemos la densidad de variantes polimórficas en **ventanas no solapadas de 250 kb (`250000` pb)** a lo largo de cada cromosoma. Los archivos resultantes se guardarán automáticamente dentro de tu carpeta `~/day03/snpdensity`.

### Paso 2: Calcular densidad de SNPs para *Nothofagus*
Ejecutamos `vcftools` filtrando exclusivamente para el individuo `Nothofagus`:

```bash
vcftools --gzvcf /home/courses/student23/01snpdensity/dataset_practico.vcf.gz \
  --indv Nothofagus \
  --non-ref-ac-any 1 \
  --SNPdensity 250000 \
  --out Nothofagus
```

* **`--indv Nothofagus`**: Selecciona únicamente los genotipos correspondientes a esta muestra.
* **`--non-ref-ac-any 1`**: **Crucial.** Cuando extraemos un solo individuo de un VCF multiespecie, muchos sitios variables en otras especies serán homocigotos iguales al genoma de referencia (`0/0`) en nuestro individuo focal. Este parámetro exige que exista al menos 1 alelo alternativo respecto a la referencia, asegurando que contemos variantes reales presentes en *Nothofagus* y no sitios monomórficos.
* **`--SNPdensity 250000`**: Divide el genoma en bloques de 250.000 pares de bases y cuenta cuántos SNPs caen dentro de cada ventana.

### Paso 3: Calcular densidad de SNPs para *Quercus* (Outgroup)
Repetimos exactamente el mismo procedimiento para *Quercus*, que actuará como nuestro grupo externo (*outgroup*) evolutivo:

```bash
vcftools --gzvcf /home/courses/student23/01snpdensity/dataset_practico.vcf.gz \
  --indv Quercus \
  --non-ref-ac-any 1 \
  --SNPdensity 250000 \
  --out Quercus
```
* **¿Por qué incluir un *outgroup*?** Al mapear lecturas de dos géneros divergentes (*Nothofagus* y *Quercus*) contra un mismo genoma de referencia, podemos distinguir qué patrones de densidad de SNPs se deben a características estructurales del genoma de referencia (como centrómeros o regiones repetitivas) y cuáles reflejan divergencia evolutiva real.

### Paso 4: Inspeccionar los archivos de salida (`.snpden`)
Revisamos las primeras 5 líneas de cada tabla generada para verificar su estructura:

```bash
head -n 5 Nothofagus.snpden
```

```bash
head -n 5 Quercus.snpden
```

* **Estructura de columnas:**
  * `CHROM`: Identificador del cromosoma o *scaffold*.
  * `BIN_START`: Posición inicial (en pares de bases) de la ventana de 250 kb.
  * `SNP_COUNT`: Número absoluto de SNPs detectados en esa ventana.
  * `VARIANTS/KB`: Densidad normalizada (número de SNPs dividido por 250 kb).

---

## 4. Visualización comparativa en RStudio

Para comparar visualmente la distribución genómica de la diversidad entre ambos géneros, descargaremos las tablas desde `~/day03/snpdensity` a nuestro computador local y generaremos un mapa de calor cromosómico (*heatmap*).

### Paso 1: Descargar los archivos `.snpden` a tu computador
Abre una terminal **en tu computador local** (no en el servidor) y descarga los resultados usando `scp` *(recuerda reemplazar `studentXX` por tu usuario asignado)*:

```bash
scp -P 4603 studentXX@leftraru.nlhpc.cl:~/day03/snpdensity/*.snpden ./
```

### Paso 2: Generar el gráfico comparativo en R
Abre RStudio en la carpeta local donde descargaste los archivos y ejecuta el siguiente script:

```r
library(ggplot2)
library(dplyr)

# 1. Cargar los resultados de ambos géneros y etiquetarlos
df_notho <- read.table("Nothofagus.snpden", header = TRUE) %>%
  mutate(Especie = "Nothofagus")

df_quercus <- read.table("Quercus.snpden", header = TRUE) %>%
  mutate(Especie = "Quercus (Outgroup)")

# 2. Unir ambos datasets en una sola tabla para graficar en conjunto
df_total <- bind_rows(df_notho, df_quercus)

# 3. Definir el tope de la escala común (percentil 98)
# Esto evita que ventanas atípicas extremadamente densas (outliers) saturen
# toda la paleta de colores y oculten la variación normal del resto del genoma.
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

# 5. Guardar resultado en alta resolución
ggsave("comparacion_Nothofagus_vs_Quercus.png", plot = p_comparativo, width = 12, height = 6, dpi = 300)
```

---

## 5. Revisar la imagen generada

Una vez guardado el archivo `comparacion_Nothofagus_vs_Quercus.png`:

* **Si trabajaste en RStudio local:** Abre directamente el archivo `.png` desde tu explorador de archivos o desde la pestaña *Files* de RStudio.
* **Si trabajaste directamente en el servidor mediante Visual Studio Code (VS Code):** Haz doble clic sobre el archivo `comparacion_Nothofagus_vs_Quercus.png` en el panel izquierdo para previsualizarlo.
* **Si trabajaste en el servidor por terminal y quieres descargarlo:**
  ```bash
  scp -P 4603 studentXX@leftraru.nlhpc.cl:~/day03/snpdensity/*.png ./
  ```
  
