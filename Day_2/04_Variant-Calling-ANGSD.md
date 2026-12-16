# Llamado de variantes con ANGSD (*genotype likelihoods*)

- **ANGSD** ([Korneliussen et al., 2014](https://doi.org/10.1186/s12859-014-0356-4)) → datos de baja cobertura (lcWGS), usando *genotype likelihoods* en lugar de genotipos fijos

### 1.0 Los datos: otra especie, otro diseño

Para esta sesión cambiaremos de especie. Usaremos datos de la **mosca de los cuernos** (*Haematobia irritans*), una plaga del ganado bovino:

- **30 individuos** secuenciados por separado (no en pools), 10 de cada una de tres localidades de Chile: Quellón, Quillota y Talca.
- Secuenciación de genoma completo de **baja cobertura** (*low-coverage whole genome sequencing*, lcWGS): pocas lecturas por individuo en cada sitio.
- Para el taller usamos solo el primer cromosoma, submuestreado.

Esto nos permite comparar tres situaciones que encontrarán en sus propios proyectos:

| Diseño | Ejemplo | ¿Qué sabemos en cada sitio? | Enfoque habitual |
|:--|:--|:--|:--|
| Individuos con **alta** cobertura (más de ~15–20X) | Genomas de referencia, estudios clínicos | El genotipo de cada individuo, con bastante certeza | Genotipos "duros" (FreeBayes, GATK) → VCF |
| Individuos con **baja** cobertura (~1–5X) | *H. irritans* (esta sesión) | Solo una idea aproximada del genotipo de cada individuo | *Genotype likelihoods* (ANGSD) |
| **Pools** de individuos | *D. suzukii* (Day02_03) | La frecuencia alélica de la población, pero no los genotipos | Conteos de lecturas por pool (FreeBayes `-K`) → `poolfstat`, `BayPass` |

### 1.1 Comparación de aproximaciones

En este taller hemos explorado dos aproximaciones distintas para estudiar la variación genética a partir de datos de secuenciación masiva (NGS). Entender cuándo usar cada una es clave para cualquier estudio.

1. FreeBayes: el enfoque del "*hard calling*"
FreeBayes es un llamador de variantes (*variant caller*) basado en un modelo bayesiano. Para individuos, su objetivo es decidir, para cada posición y cada individuo, si el genotipo es homocigoto (AA, TT) o heterocigoto (AT).
  - Resultado: un archivo VCF con genotipos definidos (`GT`). FreeBayes también calcula verosimilitudes (`GL`, las vimos en Day02_03), pero el resultado que usan la mayoría de los programas es el genotipo elegido.
  - Ventaja: los resultados son fáciles de interpretar y compatibles con casi todas las herramientas de genética.
  - Limitación: si la cobertura es baja (pocas lecturas por sitio), el programa se ve obligado a "adivinar" el genotipo, lo que introduce sesgos y errores que se propagan en los análisis posteriores.
  - En nuestro caso con *D. suzukii* lo usamos de otra forma: con `-K`, para obtener **conteos de lecturas por pool**, no genotipos.

2. ANGSD: el enfoque de "probabilidades"
ANGSD (*Analysis of Next Generation Sequencing Data*) representa un cambio de paradigma. En lugar de forzar una decisión sobre qué genotipo tiene cada individuo, ANGSD calcula la **verosimilitud de cada genotipo** (*genotype likelihoods*) y trabaja directamente con ellas.
  - Resultado: archivos de frecuencias alélicas (`.mafs.gz`) y de verosimilitudes de genotipos (`.beagle.gz`).
  - Filosofía: "No estoy seguro de si este individuo es AT o AA, así que mantendré ambas posibilidades para el análisis estadístico final".
  - Ventaja: es una de las herramientas más usadas para datos **individuales de baja o media cobertura**. Al no "llamar" genotipos, evita errores sistemáticos y permite estimar frecuencias alélicas, estructura poblacional (PCA) y diversidad nucleotídica de forma mucho más precisa.
  - Limitación: está pensado para **individuos**. No es la herramienta adecuada para Pool-seq, donde cada muestra es una mezcla de muchos individuos.

En resumen: mientras que FreeBayes nos da un veredicto (VCF), ANGSD nos da una estimación estadística que preserva la incertidumbre de los datos crudos.

<details>
<summary><strong>Intuición: ¿qué es un <em>genotype likelihood</em>?</strong></summary>

Supongamos un sitio donde la referencia tiene `C` y existe un alelo alternativo `G`. Un individuo tiene **n lecturas en ese sitio, y todas dicen `C`**. ¿Cuál es su genotipo?

El *genotype likelihood* responde: **¿qué tan probable es observar estas lecturas si el genotipo fuera cada una de las opciones?** Suponiendo una probabilidad de error de secuenciación de 1 %:

- Si es **CC**, cada lectura dice `C` con probabilidad 0,99.
- Si es **CG**, cada lectura tiene 50 % de probabilidad de venir de la copia `C`.
- Si es **GG**, solo veríamos `C` por error (probabilidad 0,01 por lectura).

| Lecturas (todas `C`) | P(datos \| CC) | P(datos \| CG) | P(datos \| GG) | CC es ... veces más verosímil que CG |
|:--:|:--:|:--:|:--:|:--:|
| 1 | 0,99 | 0,50 | 0,01 | 2 |
| 2 | 0,98 | 0,25 | 0,0001 | 4 |
| 5 | 0,95 | 0,031 | ~0 | 30 |
| 10 | 0,90 | 0,001 | ~0 | más de 900 |

Con 1 o 2 lecturas, **no podemos distinguir bien entre CC y CG**: un heterocigoto produce fácilmente 2 lecturas iguales por azar. Un llamador de genotipos "duros" diría CC y seguiría adelante como si fuera seguro. ANGSD, en cambio, guarda los tres valores y los usa todos en los cálculos siguientes. Con 10 lecturas la duda prácticamente desaparece, y ahí los dos enfoques dan resultados similares.

ANGSD hace este cálculo en cada sitio y para cada individuo, usando la calidad real de cada base en lugar de un 1 % fijo.

</details>

### 1.2 Nota sobre la ejecución en el taller

El análisis con ANGSD es computacionalmente más intenso que los pasos anteriores, ya que realiza cálculos estadísticos complejos para cada sitio del genoma. Debido a que el tiempo de nuestra sesión es limitado y queremos priorizar la interpretación de los datos biológicos, no ejecutaremos este script en vivo.

En su lugar, realizaremos las siguientes actividades:

1. Análisis del script: desglosaremos la lógica del comando para entender cómo se configuran los filtros de calidad y los modelos probabilísticos.
2. Exploración de resultados: utilizaremos archivos precalculados (idénticos a los que generaría el script) para aprender a leer y extraer información de los formatos de salida de ANGSD.

Este enfoque nos permite entender la "caja negra" del software sin las esperas del procesamiento, asegurando que tengamos tiempo suficiente para discutir qué nos dicen estos datos sobre las poblaciones de *Haematobia irritans*.

### 1.3 Script ANGSD

El script necesario para realizar este análisis se encuentra disponible en la carpeta de scripts del Día 2 en el servidor del curso:

```bash
/home/courses/$USER/Day02/scripts/angsd_haema.sbatch
```

El script usa el ambiente `haema_angsd` (ANGSD 0.940) instalado en la cuenta `student24`, igual que hicimos con FreeBayes: lo activa por su ruta completa, `conda activate /home/courses/student24/.conda/envs/haema_angsd`, así que pueden lanzarlo desde su cuenta sin instalar nada. Si quieren revisar (o, fuera del taller, ejecutar) la versión actualizada, cópienla primero desde `student24`:

```bash
cp /home/courses/student24/Day02/scripts/angsd_haema.sbatch /home/courses/$USER/Day02/scripts/
grep "conda activate" /home/courses/$USER/Day02/scripts/angsd_haema.sbatch
```

Ahora analicemos el detalle del script. Como ya vimos en los scripts previos, la primera sección es la **cabecera y configuración del entorno**. Esta parte le indica al sistema operativo y al gestor de tareas (SLURM) cómo debe ejecutarse el script y qué recursos necesita. La segunda sección es la de **definición de rutas y organización**, donde definimos las variables que el script utilizará. Luego, tenemos la sección de **carga de ambiente y gestión de software**.

Sección **configuración de hilos y filtros de calidad**: en esta etapa preparamos las variables que ANGSD utilizará para decidir qué datos son lo suficientemente buenos para ser analizados.

```bash
THREADS=${SLURM_CPUS_PER_TASK:-4}

# Filtros de cobertura y presencia
MIN_IND=25          # sitio presente en al menos 25 de los 30 individuos
MIN_DP_IND=1        # al menos 1 lectura por individuo
MIN_DP_TOTAL=15     # profundidad total mínima (suma de los 30 individuos)
MAX_DP_TOTAL=100    # profundidad total máxima (evita regiones repetitivas)

# Calidad de mapeo y base
MIN_MAPQ=20
MIN_Q=20
SNP_PVAL=1e-6
```

El detalle de la gestión de estos parámetros es el siguiente:
- `THREADS`: al igual que en los scripts anteriores, sincronizamos el software con los núcleos pedidos a SLURM. ANGSD es muy eficiente utilizando múltiples hilos para procesar diferentes regiones del genoma simultáneamente.
- `MIN_IND 25`: este es uno de los filtros más importantes. Le indica a ANGSD que solo analice sitios que tengan datos en, al menos, 25 de los 30 individuos. Esto asegura que nuestras estimaciones de frecuencias alélicas representen a la población y no a unos pocos individuos aislados.
- `MIN_DP_IND` y `MIN_DP_TOTAL`: controlamos la profundidad de lectura (cobertura). Exigimos al menos 1 lectura por individuo y un total de 15 lecturas sumando a todos. Esto evita zonas de baja confianza donde el error de secuenciación podría confundirse con variantes reales. Noten lo bajo que es este umbral comparado con un estudio de alta cobertura: 15 lecturas repartidas entre 30 individuos es, en promedio, **0,5 lecturas por individuo**. Esto solo es posible porque ANGSD no necesita decidir el genotipo de cada uno.
- `MAX_DP_TOTAL 100`: ponemos un límite superior (unas 3 lecturas por individuo en promedio). Si un sitio tiene más de 100 lecturas, cuando lo esperado es mucho menos, probablemente se deba a un error de ensamblaje o a una región repetitiva que "atrapó" lecturas de otras partes del genoma.
- `MIN_MAPQ` y `MIN_Q`: filtramos lecturas mal mapeadas (calidad de mapeo < 20) y bases individuales donde el secuenciador no estuvo seguro de su lectura (calidad Phred < 20).
- `SNP_PVAL 1e-6`: a diferencia de los métodos tradicionales, ANGSD usa un test estadístico para identificar SNPs. Compara la hipótesis de que un sitio es variable frente a la de que es constante. Solo los sitios con un valor p menor a 10⁻⁶ se consideran SNPs.

Sección **ejecución de ANGSD (GL + MAF + BEAGLE)**. En este bloque invocamos el comando principal. A diferencia de otros programas que requieren múltiples pasos, ANGSD puede realizar el filtrado, el cálculo de verosimilitudes y la estimación de frecuencias en una sola ejecución.

```bash
angsd \
  -b "${BAMLIST}" \
  -ref "${REF}" \
  -out "${PREFIX}" \
  -nThreads "${THREADS}" \
  -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 -C 50 \
  -minMapQ "${MIN_MAPQ}" \
  -minQ "${MIN_Q}" \
  -minInd "${MIN_IND}" \
  -setMinDepthInd "${MIN_DP_IND}" \
  -setMinDepth "${MIN_DP_TOTAL}" \
  -setMaxDepth "${MAX_DP_TOTAL}" \
  -doCounts 1 \
  -GL 1 \
  -doMajorMinor 1 \
  -doMaf 1 \
  -doGlf 2 \
  -rmTriallelic 0.05 \
  -SNP_pval "${SNP_PVAL}"
```

El desglose de los módulos específicos de ANGSD es el siguiente:
- Preprocesamiento de lecturas:
  - `-b`: un archivo de texto con la ruta a un BAM por línea (aquí, 30 BAM, uno por individuo). El orden de esta lista define el orden de los individuos en los resultados (`Ind0`, `Ind1`, ...).
  - `-uniqueOnly 1`: descarta lecturas que no mapean de forma única en el genoma.
  - `-remove_bads 1`: descarta lecturas marcadas como "malas" en el BAM. En nuestra versión de ANGSD (0.940) corresponde a las que tienen el flag 512 (no pasaron el control de calidad del secuenciador).
  - `-only_proper_pairs 1`: solo utiliza pares de reads (R1 y R2) que mapearon a la distancia y orientación esperada.
  - `-C 50`: reduce la calidad de mapeo de las lecturas con muchas diferencias respecto de la referencia (*mismatches*), igual que en samtools. Se recomienda para lecturas mapeadas con BWA.

- Cálculo de verosimilitudes y frecuencias:
  - `-GL 1`: activa el modelo de *genotype likelihoods* (el mismo modelo que usa samtools). En lugar de decidir un genotipo fijo, calcula la verosimilitud de todos los posibles genotipos basándose en la calidad de las bases y la cobertura.
  - `-doMajorMinor 1`: indica al programa que determine cuáles son los alelos mayoritario y minoritario a partir de las verosimilitudes. Esto es esencial para estudios de poblaciones.
  - `-doMaf 1`: calcula la frecuencia del alelo minoritario (MAF) suponiendo que ya conocemos cuáles son los alelos mayor y menor (por eso la columna se llama `knownEM`). Esta frecuencia no se obtiene contando genotipos, sino estimándola estadísticamente para compensar la baja cobertura.

- Formatos de salida:
  - `-doGlf 2`: exporta las verosimilitudes de los genotipos en formato BEAGLE. Este archivo es la entrada estándar para análisis posteriores como PCAngsd (estructura poblacional), NGSadmix (ancestría) o imputación.
  - `-doCounts 1`: obliga al programa a realizar un conteo de bases por sitio, necesario para aplicar los filtros de profundidad (`-setMinDepth`).
  - `-rmTriallelic 0.05`: descarta los sitios donde hay evidencia de un tercer alelo (valor p < 0,05). Así nos quedamos con sitios bialélicos, que son los que asumen los análisis posteriores.

### 1.4 Entendiendo los resultados de ANGSD

Previamente corrimos ANGSD y ahora copiaremos los resultados a cada una de sus cuentas y entraremos a esa carpeta:

```bash
cp -r \
  /home/courses/student24/Day02_Backup/ANGSD \
  /home/courses/${USER}/Day02/

cd /home/courses/${USER}/Day02/ANGSD
ls -lh
```

Encontraremos varios archivos con el prefijo definido en el script (`hi_chr1_demo`). Cada uno tiene una función específica para los análisis posteriores:
- `.mafs.gz`: es el archivo principal para el análisis de variantes. Contiene la posición de cada SNP, los alelos identificados como mayoritario y minoritario, y la frecuencia alélica estimada. A diferencia de un VCF, aquí no vemos individuos, sino la información agregada de la población.
- `.beagle.gz`: contiene las verosimilitudes de los genotipos para cada individuo en cada sitio. Es un formato especializado que se utiliza como entrada para herramientas de estructura poblacional (como PCAngsd) o para estimar niveles de mezcla (NGSadmix).
- `.arg`: es un archivo de texto plano que registra la versión de ANGSD, el comando exacto, la fecha y todos los parámetros utilizados (incluidos los valores por defecto que no indicamos). Es la pieza clave para la reproducibilidad: si necesitas publicar tus resultados, este archivo te dice exactamente qué filtros aplicaste. Pueden verlo con `head -n 5 hi_chr1_demo.arg`.
- `.PARAMS.txt`: un resumen breve de los filtros que guardamos nosotros al correr el análisis, más fácil de leer que el `.arg`.
- `.mafs.gz` y `.beagle.gz` son los que generó nuestro análisis. Con otras opciones, ANGSD puede generar además archivos `.glf.gz` (verosimilitudes en formato binario, con `-doGlf 1`) o `.saf.gz` (con `-doSaf 1`), que se usan para estimar el espectro de frecuencias (SFS) y la diversidad nucleotídica (theta, pi, D de Tajima). Estos no están en nuestra carpeta.

### 1.5 Exploración del archivo de frecuencias (`.mafs.gz`)

Primero veamos cuántas variantes contiene el archivo. Como el archivo está comprimido, usaremos `zcat`, y con `tail -n +2` nos saltamos la primera línea (el encabezado):

```bash
zcat hi_chr1_demo.mafs.gz | tail -n +2 | wc -l
```

Resultado: **500.825 SNPs** en el cromosoma.

Ahora veamos el contenido del archivo. Nuevamente utilizaremos `zcat` para ver el archivo comprimido y `column` para visualizar el contenido de forma ordenada:

```bash
# Ver las primeras 10 líneas de forma tabulada
zcat hi_chr1_demo.mafs.gz | head -n 10 | column -t
```

El resultado es:
```text
chromo          position  major  minor  ref  knownEM   pK-EM         nInd
chrNC_134397.1  49209     G      C      G    0.310517  0.000000e+00  26
chrNC_134397.1  49258     T      A      T    0.396609  0.000000e+00  27
chrNC_134397.1  49404     C      T      C    0.419747  0.000000e+00  28
chrNC_134397.1  49594     T      C      T    0.402129  0.000000e+00  28
chrNC_134397.1  49595     T      A      T    0.402129  0.000000e+00  28
chrNC_134397.1  49655     T      A      T    0.338172  0.000000e+00  26
chrNC_134397.1  49728     T      C      T    0.403223  0.000000e+00  26
chrNC_134397.1  49759     T      C      T    0.406952  0.000000e+00  27
chrNC_134397.1  49860     C      T      C    0.208673  2.220446e-16  27
```

Desglose de columnas del archivo `.mafs`:
- `chromo` y `position`: identifican la ubicación exacta del SNP en el genoma.
- `major`: el alelo más frecuente en el conjunto de datos analizado.
- `minor`: el alelo menos frecuente (la variante).
- `ref`: el nucleótido que aparece en el genoma de referencia. En la mayoría de los casos `ref` coincide con `major`, pero no siempre (ver más abajo).
- `knownEM`: es la frecuencia del alelo minoritario (MAF) estimada mediante un algoritmo de *Expectation-Maximization* (EM). Por ejemplo, en la primera fila, el alelo C tiene una frecuencia estimada del 31,05 % (0,310517).
- `pK-EM`: es el valor p del test que compara "el sitio es variable" con "el sitio no es variable". Mientras más pequeño, más evidencia hay de que el sitio es realmente un SNP. En casi todas las filas dice `0.000000e+00`: la evidencia es tan fuerte que el valor es menor de lo que el computador puede representar.
- `nInd`: el número de individuos que tenían suficientes lecturas para ser incluidos en el cálculo de ese sitio específico. Recuerden que pusimos un filtro de `-minInd 25`, por eso todos los valores son iguales o superiores a 25. En nuestro archivo, el promedio es 26,6 de 30 individuos: en un sitio típico, 3 o 4 individuos no tienen ninguna lectura.

**¿Por qué `major` y `ref` no siempre coinciden?** En nuestro archivo, en **105.421 SNPs (21 %)** el alelo mayoritario de nuestras 30 moscas **no** es el de la referencia. Esto es esperable: el genoma de referencia proviene de uno o pocos individuos, que pueden tener el alelo menos común en muchos sitios, y nuestras poblaciones pueden ser distintas de la población de donde proviene la referencia. Pueden comprobarlo con:

```bash
zcat hi_chr1_demo.mafs.gz | awk 'NR > 1 && $3 != $5' | wc -l
```

Es muy común que en los estudios de genética de poblaciones solo nos interesen los SNPs comunes (aquellos con una frecuencia mayor al 5 %), ya que los SNPs muy raros pueden ser específicos de una sola familia o incluso errores residuales. Para verlos, vamos a filtrar SNPs por frecuencia (MAF).

Vamos a usar `zcat` y `awk` para contar cuántos de nuestros SNPs tienen una frecuencia mayor al 5 % (`knownEM > 0.05`).

```bash
# Explicación del comando:
# 1. zcat abre el archivo
# 2. awk se salta la primera línea (encabezado, NR > 1) y filtra si la columna 6 (knownEM) es mayor a 0.05
# 3. wc -l cuenta las líneas resultantes
zcat hi_chr1_demo.mafs.gz | awk 'NR > 1 && $6 > 0.05' | wc -l
```

Resultado: **474.090 SNPs** (95 %) tienen MAF > 5 %; solo 26.735 están por debajo. Si agrupamos los SNPs por frecuencia, la distribución es:

| MAF | Número de SNPs |
|:--:|:--:|
| 0,0 – 0,1 | 105.808 |
| 0,1 – 0,2 | 144.842 |
| 0,2 – 0,3 | 96.343 |
| 0,3 – 0,4 | 78.506 |
| 0,4 – 0,5 | 75.326 |

Hay pocos SNPs raros (< 5 %) porque, con 30 individuos de baja cobertura, un alelo presente en una o dos moscas deja muy pocas lecturas y difícilmente supera el filtro `-SNP_pval 1e-6`. Es un recordatorio de que **los filtros y el diseño del muestreo moldean el espectro de frecuencias que observamos**.

<details>
<summary><strong>Detalles ANGSD: <code>knownEM</code> y <code>pK-EM</code></strong></summary>

Debemos recordar que, con baja cobertura, ANGSD no está seguro de cuál es el genotipo de cada individuo: solo tiene las verosimilitudes de cada genotipo posible.

1. `knownEM`: la frecuencia alélica

En un mundo ideal, si tenemos 10 individuos y cada uno tiene 2 alelos (20 alelos en total), y contamos 4 variantes, la frecuencia es 4/20 = 0,20. Pero en NGS de baja cobertura, esto falla porque a veces no vemos el segundo alelo de un heterocigoto.

El algoritmo EM (*Expectation-Maximization*) funciona así:
- *Expectation* (E): basándose en una frecuencia inicial "adivinada", calcula qué tan probable es que cada individuo sea homocigoto o heterocigoto.
- *Maximization* (M): suma esas probabilidades para actualizar la frecuencia global de la población.
- Ciclo: repite esto hasta que la frecuencia ya no cambia.

¿Por qué es mejor? Porque si un individuo tiene solo 2 lecturas y ambas son "C", el algoritmo EM no asume automáticamente que es homocigoto CC. Considera la probabilidad de que sea un heterocigoto CG donde simplemente no tuvimos la suerte de leer la G (ver la tabla de la sección 1.1). El valor 0,310517 es el resultado de este "consenso estadístico" de toda la población.

2. `pK-EM`: la validación

Esta columna responde a la pregunta: **¿este sitio es realmente variable o el programa está equivocado?**

ANGSD realiza un test de razón de verosimilitudes (*Likelihood Ratio Test*, LRT). Compara dos escenarios:
- Modelo A (H0): la frecuencia del alelo minoritario es cero (todos son iguales; cualquier diferencia es error de secuenciación).
- Modelo B (H1): la frecuencia del alelo minoritario es mayor a cero (hay un SNP real).

El `pK-EM` es el valor p de esa comparación.
- Si el valor es grande (por ejemplo 0,05), los datos son perfectamente compatibles con que la "variante" sea solo ruido.
- Si el valor es extremadamente pequeño (por ejemplo 2,22 × 10⁻¹⁶ o 0,0000e+00), los datos son muy difíciles de explicar sin un SNP real.

Cuando vemos `0.000000e+00` en casi todas las filas, no significa que la probabilidad de error sea cero absoluto, sino que es tan pequeña que el computador ya no tiene decimales para mostrarla. Además, como aplicamos el filtro `-SNP_pval 1e-6`, ya descartamos de antemano todos los sitios donde el valor p era mayor a 0,000001.

</details>

### 1.6 Exploración del archivo de verosimilitudes (`.beagle.gz`)

Este es el archivo que usarán los análisis de estructura poblacional (PCA, ancestría). Veamos las primeras columnas de las primeras líneas:

```bash
# Primeras 3 líneas y primeras 12 columnas (los 3 primeros individuos)
zcat hi_chr1_demo.beagle.gz | head -n 3 | cut -f 1-12 | column -t
```

```text
marker                allele1  allele2  Ind0      Ind0      Ind0      Ind1      Ind1      Ind1      Ind2      Ind2      Ind2
chrNC_134397.1_49209  2        1        0.800003  0.199997  0.000000  0.800003  0.199997  0.000000  0.333333  0.333333  0.333333
chrNC_134397.1_49258  3        0        0.000003  0.999982  0.000015  0.800003  0.199997  0.000000  0.333333  0.333333  0.333333
```

| Columna | Significado |
|:--|:--|
| `marker` | Cromosoma y posición del SNP, unidos con `_`. |
| `allele1`, `allele2` | Alelos mayor y menor, codificados como números: **0 = A, 1 = C, 2 = G, 3 = T**. En el primer SNP, `2` y `1` son G y C, igual que en el `.mafs` (major G, minor C). |
| `Ind0 Ind0 Ind0` | Tres columnas por individuo: las verosimilitudes de los genotipos **mayor/mayor**, **mayor/menor** y **menor/menor**, normalizadas para que sumen 1. Los individuos están en el mismo orden que en la lista de BAM (`-b`). |

El archivo tiene 3 + 30 × 3 = **93 columnas**. Para verificarlo: `zcat hi_chr1_demo.beagle.gz | head -n 1 | awk '{print NF}'`.

**Leyendo los primeros individuos:**

- `Ind0` en el primer SNP: `0.80  0.20  0.00` → lo más probable es que sea homocigoto G/G, pero hay un 20 % de verosimilitud de que sea heterocigoto G/C. Es el patrón típico de un individuo con **una o dos lecturas, todas del alelo mayor**: no podemos descartar que sea heterocigoto.
- `Ind0` en el segundo SNP: `0.000003  0.999982  0.000015` → casi con certeza heterocigoto T/A. Para estar tan seguro, el individuo tuvo que mostrar lecturas con **ambos** alelos.
- `Ind2` en ambos SNPs: `0.333333  0.333333  0.333333` → los tres genotipos son igual de verosímiles. **Este individuo no tiene ninguna lectura en ese sitio**: es un dato faltante, pero ANGSD no lo elimina, simplemente lo representa como "no sé nada".

**¿Qué tan seguros estamos en general?** Si recorremos todo el archivo (500.825 SNPs × 30 individuos = 15 millones de genotipos):

| Situación | Porcentaje de los genotipos |
|:--|:--:|
| Sin datos (`0.333 0.333 0.333`) | 11,3 % |
| Un genotipo con verosimilitud ≥ 0,95 ("seguro") | 22,2 % |
| El resto: con algo de información, pero incierto | ~66 % |

Es decir, **en dos de cada tres casos no podríamos asignar un genotipo con confianza**. Si forzáramos genotipos "duros" con estos datos, estaríamos inventando buena parte de la información. Esta tabla resume por qué usamos ANGSD con datos de baja cobertura.

<details>
<summary><strong>¿Cómo calculamos esos porcentajes?</strong></summary>

Con un `awk` que recorre las columnas de tres en tres (opcional, toma uno o dos minutos):

```bash
zcat hi_chr1_demo.beagle.gz | awk 'NR > 1 {
  for (i = 4; i <= NF; i += 3) {
    total++
    if ($i > 0.3333 && $i < 0.3334 && $(i+1) > 0.3333 && $(i+1) < 0.3334) faltante++
    max = $i; if ($(i+1) > max) max = $(i+1); if ($(i+2) > max) max = $(i+2)
    if (max >= 0.95) seguro++
  }
} END {
  printf "Genotipos: %d | Sin datos: %.1f%% | Seguros (>=0.95): %.1f%%\n", total, 100*faltante/total, 100*seguro/total
}'
```

</details>

### 1.7 Conclusión ANGSD

A lo largo de esta sesión hemos visto que ANGSD es la herramienta de elección para datos individuales de baja cobertura, ya que nos permite trabajar con la incertidumbre de los datos sin sesgar los resultados. Sin embargo, en bioinformática no existe una herramienta única para todo.

1. Las limitaciones del enfoque probabilístico

A pesar de su robustez, los *genotype likelihoods* no son universales. Muchos análisis clásicos y herramientas de amplio uso requieren genotipos duros (*hard calls*) para funcionar. Por ejemplo, programas como PLINK (asociación y estructura) o VCFtools están diseñados para leer genotipos definidos (0/0, 0/1, 1/1). Los estudios de asociación con baja cobertura suelen **imputar** los genotipos antes del análisis para recuperar poder estadístico. ADMIXTURE, el programa más usado para estimar qué porcentaje de ancestría tiene cada individuo, no lee verosimilitudes; requiere genotipos duros y, preferiblemente, sin datos faltantes; de lo contrario, los resultados de las proporciones de mezcla pueden ser erróneos.

Por eso, alrededor de ANGSD existe un conjunto de programas que hacen esos mismos análisis **directamente desde las verosimilitudes**:

| Análisis | Con genotipos duros (VCF) | Con *genotype likelihoods* (ANGSD) |
|:--|:--|:--|
| PCA / estructura | PLINK, smartpca | PCAngsd (lee el `.beagle.gz`) |
| Ancestría / mezcla | ADMIXTURE, STRUCTURE | NGSadmix (lee el `.beagle.gz`) |
| Diversidad y SFS (π, θ, D de Tajima) | VCFtools | `realSFS` y `thetaStat` (desde `.saf.gz`) |
| Desequilibrio de ligamiento | PLINK | ngsLD |
| Parentesco | KING, PLINK | ngsRelate |

2. El puente bayesiano: probabilidades posteriores

Entonces, ¿qué hacemos si tenemos datos de baja cobertura pero necesitamos genotipos duros? La gracia de este flujo de trabajo es que no tenemos que elegir entre un extremo u otro.

Podemos utilizar las verosimilitudes calculadas y combinarlas con un *prior* (una expectativa biológica, como el equilibrio de Hardy-Weinberg con las frecuencias alélicas de la población). Mediante el teorema de Bayes, esto nos permite obtener **probabilidades posteriores** de cada genotipo.

Estas probabilidades posteriores nos permiten hacer un llamado duro de variantes (*hard calling*) informado, donde el genotipo final asignado ha tenido en cuenta la incerteza de la secuenciación. En ANGSD esto se hace con `-doPost 1` (calcula las probabilidades posteriores usando la frecuencia alélica como *prior*) junto con `-doGeno` (escribe los genotipos), y con `-postCutoff 0.95` se dejan como faltantes los genotipos cuya probabilidad posterior no alcanza el 95 %. Otra alternativa es imputar los genotipos con programas como BEAGLE, que aprovechan además la información de los SNPs vecinos. Es, en esencia, la forma más honesta y estadísticamente rigurosa de obtener genotipos cuando nuestros datos no son perfectos.
