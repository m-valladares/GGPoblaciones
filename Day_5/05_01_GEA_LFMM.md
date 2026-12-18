# Asociación Genotipo–Ambiente (GEA): LFMM

La mosca de los cuernos (*Haematobia irritans*) llegó a Chile en 1993 y hoy ocupa un gradiente latitudinal de más de 1.000 km: desde el clima mediterráneo de Quillota hasta el clima frío y lluvioso de Quellón. Si algunas variantes genéticas ayudan a la mosca a tolerar estas condiciones, sus frecuencias deberían cambiar a lo largo del gradiente ambiental. Los análisis de **asociación genotipo–ambiente** (GEA, por *genotype–environment association*) buscan justamente esos SNPs.

El problema es que el gradiente ambiental coincide con el geográfico: Quellón es más fría **y** está más lejos de Quillota. Las poblaciones lejanas también se diferencian por deriva y aislamiento por distancia (lo vimos ayer con EEMS), y eso cambia las frecuencias de **todo** el genoma, no solo de los SNPs bajo selección. Un buen método GEA tiene que separar las dos cosas.

En este taller usaremos **LFMM** (*Latent Factor Mixed Models*; [Caye et al. 2019](https://doi.org/10.1093/molbev/msz008)), que prueba cada SNP por separado y corrige por la estructura poblacional con "factores latentes". Después, en el taller de RDA y pRDA, veremos la aproximación multivariada. Al final (opcional), usaremos los SNPs asociados para estimar el **riesgo de no-adaptación** (RONA) frente al clima proyectado.

### 1. Preparación: datos y ambiente

Copiemos los datos y scripts a nuestra cuenta:

```bash
cp -r /home/courses/student24/Day05 /home/courses/${USER}/
ls /home/courses/${USER}/Day05/LFMM
```

Deberían ver los scripts numerados del `01` al `07` y tres archivos de datos: `genotypes_50k_num_workshop.rds`, `env_present.csv` y `env_future_2060_ssp585.csv`.

Todo el taller se hace con `Rscript` dentro de un nodo de cómputo, con un ambiente que ya está instalado en la cuenta `student24` (R con `lfmm`, `qvalue` y `vegan`, y Python con `pyRona`). **No instalaremos nada.**

```bash
srun -p mi100 --reservation=mi100_genom -n 1 -c 2 --mem=4G --time=02:00:00 --pty bash
```

```bash
module purge
module load miniconda3/24.7.1-zen4-5
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /home/courses/student24/.conda/envs/gea
cd /home/courses/${USER}/Day05/LFMM
```

<details>
<summary><strong>Plan B: copiar TODOS los resultados del taller desde <code>student24</code></strong></summary>

Si algo falla (el clúster está lento o se cae, el ambiente no carga en su cuenta, o se atrasaron), copien la corrida completa y sigan con la interpretación:

```bash
mkdir -p /home/courses/${USER}/Day05
cp -r /home/courses/student24/Day05_Backup/LFMM_OK /home/courses/${USER}/Day05/
ls /home/courses/${USER}/Day05/LFMM_OK /home/courses/${USER}/Day05/LFMM_OK/pyrona
```

La carpeta `LFMM_OK` tiene todas las tablas y figuras de las secciones 2 a 5 (con K = 2).

</details>

<details>
<summary><strong>Cómo se creó el ambiente <code>gea</code> (referencia, no lo ejecuten durante el curso)</strong></summary>

```bash
conda create -p /home/courses/student24/.conda/envs/gea -c conda-forge -c bioconda \
  "r-base=4.4" bioconductor-qvalue r-vegan r-psych r-ggplot2 r-dplyr r-tidyr \
  r-rcpp r-rcppeigen r-rspectra r-foreach r-purrr r-mass c-compiler cxx-compiler make \
  "python=3.11" numpy matplotlib pip
conda activate /home/courses/student24/.conda/envs/gea
Rscript -e 'install.packages("lfmm", repos = "https://cloud.r-project.org")'
pip install --no-deps pyRona==0.4.4
```

El paquete `lfmm` no está en conda, así que se compila desde CRAN dentro del ambiente. El script completo es `setup/instalar_gea.sh`.

</details>

#### 1.1 Los datos genómicos

`genotypes_50k_num_workshop.rds` es una matriz de **30 individuos × 50.000 SNPs** del cromosoma 1 (10 de Quellón, 10 de Quillota y 10 de Talca, en ese orden). Cada valor es el número de copias del alelo menor (0, 1 o 2).

LFMM, igual que el RDA, necesita **genotipos duros** y una **matriz completa**, así que no puede leer las verosimilitudes de ANGSD. Para obtener los genotipos se usó ANGSD con:

- `-doPost 1`: calcula la probabilidad posterior de cada genotipo usando la frecuencia alélica de la muestra como *prior* (asume Hardy-Weinberg).
- `-doGeno 2`: escribe cada genotipo como el número de copias del alelo menor (0, 1, 2; `-1` = faltante).

Los datos faltantes se **imputaron por la media** de cada SNP (2 × la frecuencia alélica). Ayer vimos que una dosis sin datos cae justo en esa media: es la opción conservadora (no inventa señal), pero "encoge" la variación y suaviza las diferencias entre localidades.

#### 1.2 Los datos ambientales

`env_present.csv` tiene la longitud, la latitud y las **19 variables bioclimáticas de [WorldClim 2.1](https://www.worldclim.org/data/worldclim21.html)** (promedio 1970–2000, resolución de 2,5 minutos) para cada individuo. `env_future_2060_ssp585.csv` tiene las mismas variables proyectadas para **2061–2080** bajo el escenario **SSP5-8.5** (emisiones altas) con el modelo climático **BCC-CSM2-MR** ([CMIP6 en WorldClim](https://www.worldclim.org/data/cmip6/cmip6_clim2.5m.html)).

Las coordenadas son las mismas que usamos en EEMS: a cada individuo se le sumó una pequeña "difusión" (~0,5°) alrededor de su localidad, para que no compartan el mismo punto.

<details>
<summary><strong>Cómo se extrajo el clima (referencia, en R)</strong></summary>

```r
library(geodata)
library(terra)

coords <- read.table("coordenadas_individuos.txt", header = TRUE)   # columnas lon y lat
puntos <- vect(coords, geom = c("lon", "lat"), crs = "EPSG:4326")

bio_pres <- worldclim_global(var = "bio", res = 2.5, path = "data/")
env_present <- cbind(coords, terra::extract(bio_pres, puntos)[, -1])

bio_fut <- rast("wc2.1_2.5m_bioc_BCC-CSM2-MR_ssp585_2061-2080.tif")
env_future <- cbind(coords, terra::extract(bio_fut, puntos)[, -1])
```

</details>

### 2. Variables ambientales: ¿cuáles usar?

Las 19 variables de WorldClim están muy correlacionadas entre sí (a lo largo de Chile, el calor del verano y la sequía estival cambian juntos). Si ponemos en el modelo variables que "dicen lo mismo", no podemos saber cuál es la responsable de una asociación y las estimaciones se vuelven inestables ([Dormann et al. 2013](https://doi.org/10.1111/j.1600-0587.2012.07348.x)).

En vez de elegir a mano, partimos de **las 19 variables** y dejamos que los datos muestren su estructura. El script `01_ambiente.R` hace cuatro pasos:

1. **PCA de las 19 variables** (estandarizadas): ¿cuántos ejes climáticos independientes hay realmente?
2. **Grupos de variables correlacionadas:** un agrupamiento jerárquico deja en el mismo grupo a las variables que tienen |r| ≥ 0,7 entre todas ellas.
3. **Una variable por grupo.** Si el grupo contiene una variable que preferimos por una hipótesis biológica, se elige esa; si no, la más correlacionada con el eje principal del grupo (la más "representativa").
4. **Verificación final:** las variables elegidas deben tener |r| < 0,7 entre sí. Si no hay ninguna variable de un grupo que cumpla, ese grupo queda sin representante.

Las variables "preferidas" están en una lista editable al comienzo del script. *H. irritans* vive sobre el ganado y sus larvas se desarrollan en las fecas frescas, así que proponemos:

| Variable | Código WorldClim | Hipótesis |
|---|---|---|
| `Temp_Max_Mes_Calido` | BIO5 | El calor del verano acelera el desarrollo larval, pero también deseca las fecas |
| `Temp_Min_Mes_Frio` | BIO6 | El frío del invierno limita la supervivencia de las pupas en diapausa |
| `Precip_Trimestre_Calido` | BIO18 | La lluvia de verano mantiene húmedas las fecas |

```bash
Rscript 01_ambiente.R
cat variables_finales.txt
column -t grupos_variables.tsv
```

Salidas:
- `variables_finales.txt`: las variables que usaremos en LFMM.
- `grupos_variables.tsv`: cada variable con su grupo, su representatividad, sus cargas en PC1 y PC2, y si fue elegida.
- `ambiente_pca.png`: el PCA climático (flechas = variables, coloreadas por grupo; puntos = individuos).
- `ambiente_correlaciones.png`: correlaciones entre las 19 variables, ordenadas por grupo.
- `ambiente_por_localidad.png` y `clima_por_localidad.tsv`: las variables elegidas en cada individuo y localidad.

Descarguen las figuras a su computador (clic derecho → *Download…* en VS Code, o con `rsync`; ver la guía *Extras*).

**Para discutir:**
- ¿Cuánta varianza explican los dos primeros ejes del PCA climático? ¿Qué representa cada uno (miren qué variables cargan más en `grupos_variables.tsv`)?
- `Temp_Max_Mes_Calido` y `Precip_Trimestre_Calido` quedaron en el **mismo grupo**: ¿tiene sentido biológico que el calor y la lluvia del verano vayan juntos en Chile? Si aparecen SNPs asociados a la variable elegida, la causa podría ser cualquiera de las variables de su grupo.
- ¿Algún grupo quedó sin representante? ¿Por qué? (Revisen su correlación con las variables elegidas.)
- Revisen `ambiente_por_localidad.png`: ¿cuánto varía el clima **dentro** de cada localidad comparado con la diferencia **entre** localidades? Esa variación interna será clave en la sección 4.
- Cambien el orden de `preferidas` (por ejemplo, pongan primero `Precip_Trimestre_Calido`) y vuelvan a correr el script. ¿Cambia la selección? ¿Cambiaría la interpretación biológica?

### 3. ¿Cuántos factores latentes (K)?

LFMM modela los genotipos como:

**Genotipos = Ambiente × efectos (B) + Factores latentes (U·V) + error**

Los **K factores latentes** capturan la estructura que no medimos (historia demográfica, aislamiento por distancia). El valor de K se elige mirando cuántos ejes de estructura tienen los datos, igual que en un PCA:

```bash
Rscript 02_K_pca.R
```

Abran `K_screeplot.png` y `K_pca.png`. El *screeplot* muestra el % de varianza de cada PC: K es el número de PCs **antes del codo**, donde la curva se vuelve plana (los PCs que quedan son ruido parejo). En nuestros datos, PC1 (5,5 %) y PC2 (4,4 %) se separan del resto; desde PC3 la curva casi se aplana (4,1 %, 4,0 %, 3,9 %…), así que usaremos **K = 2**.

**Ojo:** el año pasado se usó K = 3 "porque hay tres localidades". K no se elige por el número de sitios de muestreo, sino por cuántos ejes de estructura muestran los genotipos. Además, en nuestro diseño la estructura genética (norte–sur) va en la misma dirección que el gradiente climático: los factores latentes que separan los grupos genéticos también "se llevan" la parte del clima que difiere entre ellos. Lo que queda para detectar asociaciones es, sobre todo, la variación ambiental **dentro** de cada grupo. Mientras más estructura le pedimos a los factores latentes, más señal ambiental se comen: es el gran dilema de los métodos GEA cuando la estructura y el ambiente están confundidos.

### 4. LFMM

```bash
Rscript 03_lfmm.R 2
```

El número al final es K (cámbienlo si el *screeplot* les sugiere otro valor). Un segundo número opcional es la frecuencia mínima del alelo menor (por defecto, `Rscript 03_lfmm.R 2 0.05`). El script:

1. **Quita los alelos raros** (MAF < 0,05, es decir, presentes en menos de 3 de las 60 copias). Un alelo que está en uno o dos individuos puede "asociarse" a una variable solo porque esos individuos tienen un valor ambiental extremo.
2. Estandariza las variables ambientales (media 0, desviación estándar 1), para que sus efectos sean comparables.
3. Ajusta el modelo con `lfmm_ridge()`: estima los factores latentes y el efecto de cada variable sobre cada SNP. Las variables elegidas entran **juntas**, así que cada efecto es "descontando a las demás".
4. Prueba cada SNP con `lfmm_test()` y **calibra** los p-values con el factor de inflación genómica (GIF).
5. Calcula los **q-values** (FDR) para **cada variable** y marca como candidatos los SNPs con q < 0,10.

Salidas: `lfmm_K2_resumen.txt`, `lfmm_K2_candidatos.tsv`, `lfmm_K2_histogramas.png` y `lfmm_K2_manhattan.png`.

```bash
cat lfmm_K2_resumen.txt
head lfmm_K2_candidatos.tsv
```

<details>
<summary><strong>Plan B: copiar los resultados de LFMM desde <code>student24</code></strong></summary>

```bash
mkdir -p /home/courses/${USER}/Day05
cp -r /home/courses/student24/Day05_Backup/LFMM_OK /home/courses/${USER}/Day05/
ls /home/courses/${USER}/Day05/LFMM_OK
```

Contiene las salidas de las secciones 2, 3 y 4 (K = 2) y la carpeta `pyrona` de la sección 5. Sigan leyendo desde aquí con esos archivos.

</details>

#### 4.1 ¿Cómo leer los resultados?

**1. El GIF (factor de inflación genómica).** Compara la distribución de los estadísticos observados con la esperada si ningún SNP estuviera asociado. Un GIF cercano a 1 indica que la estructura quedó bien corregida. Si es mucho mayor que 1, los p-values están inflados (demasiados falsos positivos); si es menor que 1, el test es demasiado conservador. La opción `calibrate = "gif"` divide los estadísticos por el GIF para corregirlo.

**2. El histograma de p-values** (`lfmm_K2_histogramas.png`). Si la mayoría de los SNPs es neutral, el histograma debería ser **plano**, con un pico cerca de 0 formado por los SNPs asociados. Un histograma que crece hacia 0 en todo el rango indica inflación; uno que sube hacia 1, un test demasiado conservador. Si tiene forma de **joroba** (pocos p-values bajos y muchos al medio), la calibración con el GIF corrigió de más para la mayoría de los SNPs: conviene revisar los candidatos uno por uno (sección 4.2).

**3. De p-values a q-values.** Con ~46.000 tests (los SNPs que quedan después del filtro), un umbral de p < 0,05 daría ~2.300 falsos positivos solo por azar. El **q-value** controla la *tasa de falsos descubrimientos* (FDR): con q < 0,10 aceptamos que, en promedio, hasta un 10 % de los SNPs que llamamos candidatos sean falsos positivos.

**4. El gráfico Manhattan** (`lfmm_K2_manhattan.png`). Cada punto es un SNP, ordenado a lo largo del cromosoma; en color, los candidatos de cada variable. ¿Los candidatos están dispersos o concentrados en regiones? Una región con muchos SNPs asociados puede indicar un gen bajo selección (y sus vecinos ligados), pero también una inversión o una región de bajo ligamiento.

**Nuestros resultados (K = 2, MAF ≥ 0,05):**

| Variable | GIF | SNPs con q < 0,10 |
|---|---|---|
| `Temp_Max_Mes_Calido` | 1,10 | 18 |
| `Temp_Min_Mes_Frio` | 1,22 | 114 |
| `Isotermalidad` | 1,11 | 13 |

En total, 143 SNPs asociados a al menos una variable. La temperatura mínima concentra la mayoría de los candidatos y es también la variable con el histograma menos "limpio" (forma de joroba): es la que más varía **dentro** de las localidades, sobre todo por los inviernos fríos de algunos puntos de Talca. Sin el filtro de alelos raros, esa misma variable llegaba a 222 candidatos.

#### 4.2 Mirar un candidato por dentro

Una tabla de q-values no muestra **por qué** un SNP salió asociado. El script `07_ver_snp.R` grafica el genotipo de cada individuo contra cada variable ambiental:

```bash
Rscript 07_ver_snp.R
Rscript 07_ver_snp.R V2535359 V1066700
```

Sin argumentos, grafica los 4 primeros SNPs de `lfmm_K2_candidatos.tsv`; también se le pueden dar los nombres de los SNPs que quieran revisar. Además imprime cuántos individuos de cada localidad tienen cada genotipo. Abran los `snp_<ID>.png`: ¿la asociación la sostienen muchos individuos de las tres localidades, o solo unos pocos con valores extremos?

**Para discutir:**
- ¿Qué variable tiene más SNPs asociados? ¿Es biológicamente esperable para un insecto que se cría en el estiércol?
- Repitan el análisis sin el filtro de alelos raros (`Rscript 03_lfmm.R 2 0`). ¿Cuántos candidatos aparecen ahora? Revisen algunos con `07_ver_snp.R`.
- Repitan el análisis con otro K (`Rscript 03_lfmm.R 1` y `Rscript 03_lfmm.R 3`) y comparen el GIF y el número de candidatos. ¿Qué pasa a medida que aumenta K? ¿Por qué?
- Si un SNP difiere entre Quellón y el resto por deriva, ¿lo detectaría LFMM como asociado a la temperatura? ¿Qué rol cumplen aquí los factores latentes?
- En el taller de RDA compararemos estos candidatos con los del análisis multivariado. ¿Esperan que coincidan?

### 5. (Opcional) Riesgo de no-adaptación (RONA) con pyRona

El **RONA** ([Rellstab et al. 2016](https://doi.org/10.1111/mec.13889)) es una de las formas más simples de *genomic offset*: estima cuánto deberían cambiar las frecuencias alélicas de una población, en los SNPs asociados al clima, para "seguir" al clima proyectado. Para cada SNP asociado a una variable:

1. Se ajusta una recta entre la frecuencia alélica de cada población y el valor actual de la variable.
2. Se compara la frecuencia actual con la que predice la recta para el clima **presente** y para el **futuro**.
3. El RONA de la población es la diferencia (relativa al rango de frecuencias), promediada sobre los SNPs asociados a esa variable y ponderada por el R² de cada recta.

Usaremos [pyRona](https://pyrona.readthedocs.io) (Pina-Martins et al.). pyRona trabaja con **poblaciones**: lee el nombre de la población en la primera columna de los archivos de clima, promedia el clima de sus individuos y calcula la frecuencia alélica de cada población. Por eso el script `04` prepara los archivos con ese formato:

```bash
Rscript 04_pyrona_prep.R 2
cd pyrona
head -3 clima_presente.env
bash ../05_pyrona.sh
```

El script `05` ejecuta pyRona con:
- `-pc` y `-fc`: clima presente y futuro (población + variables, una fila por individuo).
- `-geno`: genotipos de los SNPs candidatos (formato LFMM).
- `-assoc`: los q-values de LFMM (una columna por variable), y `-P 0.1`: el umbral para considerar una asociación.
- `-covars 4`: calcular el RONA para todas las variables con SNPs asociados (por defecto, solo para las 3 con más SNPs).

Salidas: `rona_resumen.tsv` (RONA por población y variable, número de SNPs y R² de las rectas) y `rona_poblaciones.png`.

**Nuestros resultados:** el RONA más alto es el de la temperatura mínima en Talca (0,50) y Quillota (0,44); en Quellón, la temperatura mínima y la máxima tienen valores parecidos (~0,33). El R² promedio de las rectas está entre 0,74 y 0,80.

**Para discutir:**
- ¿Qué población tiene el mayor RONA? ¿Para qué variable?
- pyRona agrupa a los individuos por localidad, así que cada recta se ajusta con **3 puntos** (una frecuencia alélica por localidad). ¿Cuánta confianza le darían a esa recta? Revisen el R² promedio en la tabla.
- El futuro viene de **un solo** modelo climático y un solo escenario. ¿Cómo cambiaría la conclusión con otro modelo?
- Un RONA alto no significa que la población se extinguirá: puede adaptarse (cambiar sus frecuencias), migrar o responder con plasticidad. Y en una plaga, ¿un RONA alto es una mala o una buena noticia?

### 6. Para llevar

- LFMM prueba **cada SNP por separado** y corrige la estructura con **K factores latentes**; K se elige con un PCA o *screeplot*, no con el número de localidades.
- El GIF y el histograma de p-values dicen si la corrección funcionó; los **q-values** controlan los falsos positivos.
- Cuando el ambiente y la estructura genética siguen el mismo gradiente (norte–sur), **ningún método puede separarlos del todo**: los candidatos son hipótesis para validar, no genes de adaptación demostrados.
