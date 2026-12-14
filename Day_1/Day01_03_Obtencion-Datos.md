# Obtención de datos: lecturas crudas y genoma de referencia

El objetivo de esta sesión es entender **de dónde vienen los datos** con los que trabajaremos el resto del curso: cómo se obtienen las lecturas crudas (propias y públicas), en qué formato se almacenan en NCBI, cómo se transforman en archivos FASTQ en el clúster y cómo se prepara un genoma de referencia con sus archivos complementarios.

Esta sesión es **exploratoria**: no correremos ninguno de los comandos, porque descargar y convertir los datos de un estudio real toma días y ocupa cientos de GB. Los bloques de código son extractos de los scripts que usamos en una investigación real, para que vean cómo se hace. Lo que sí haremos es **navegar en NCBI** con los enlaces de esta guía.

---

## 1. El estudio que usaremos como hilo conductor

Todo el material de *Drosophila suzukii* del curso se basa en el diseño del siguiente trabajo:

> Camus L., Rode N.O., Serga S., *et al.*, Gautier M. (2025). Adaptive challenges of past and future invasion of *Drosophila suzukii*: insights from novel genomic resources and statistical methods combining individual and pool sequencing data. *Molecular Ecology*. [https://doi.org/10.1111/mec.70192](https://onlinelibrary.wiley.com/doi/10.1111/mec.70192)

*D. suzukii* es una mosca nativa del este de Asia que en las últimas dos décadas invadió Europa y América, incluido Chile, donde es una plaga de berries y cerezas. En el paper, los autores:

1. **Construyeron un nuevo genoma de referencia** a nivel de cromosomas a partir de machos de una cepa japonesa (lo veremos en la sección 5).
2. **Reunieron datos públicos** de secuenciación de genoma completo de poblaciones de todo el mundo, depositados en NCBI por otros estudios.
3. **Secuenciaron nuevas poblaciones** y las depositaron en NCBI.

Nuestro estudio siguió la misma lógica: **6 pools propios de poblaciones chilenas** (aún no publicados) + **30 pools públicos** descargados de NCBI, para comparar poblaciones nativas e invasoras.

| ID | Población | Región | Individuos en el pool | Origen de los datos |
|:--|:--|:--|:--:|:--|
| SRR10260013 | Francia (Isla de La Reunión) | Europa | 100 | Público (NCBI) |
| SRR10260017 | China (Beijing) | Nativa | 50 | Público (NCBI) |
| SRR10260033 | Brasil (Porto Alegre) | Sudamérica | 50 | Público (NCBI) |
| SRR24598921 | Japón (Kanazawa) | Nativa | 212 | Público (NCBI) |
| SRR29639537 | Argentina (Golondrinas, Chubut) | Sudamérica | 100 | Público (NCBI) |
| SRR28145941 | Portugal (Castelo de Paiva) | Europa | 80 | Público (NCBI) |
| DSTEMU01 | Chile (Temuco) | Sudamérica | 50 | Propio (no publicado) |
| DSCHLL01 | Chile (Chillán) | Sudamérica | 50 | Propio (no publicado) |

**Comentario:** noten que los datos públicos se identifican con un código `SRR…` (lo explicaremos en la sección 3), mientras que los propios llevan el nombre que les dimos al enviarlos a secuenciar (`DSTEMU01`). Cuando publiquemos, nuestros datos también recibirán códigos `SRR`. La muestra `DSTEMU01` es la que usaremos en los talleres del martes.

<details>
<summary><strong>¿Qué es un pool y por qué importa saber cuántos individuos tiene?</strong></summary>

En **Pool-seq** se mezcla el ADN de muchos individuos (50 a 200 moscas) en una sola muestra antes de secuenciar. Es mucho más barato que secuenciar a cada individuo, pero se pierde la información individual: lo que obtenemos son **frecuencias alélicas de la población**.

Por eso, junto con las lecturas, siempre debemos guardar los **metadatos** de cada pool, en particular el número de individuos. En nuestro proyecto lo guardamos en dos tablas:

```text
# sample_meta.tsv (extracto)
ID           Nind  Nmales  Country  Location                          Region
SRR10260013  100   50      FR-Run   EUR: France (La Reunion Island)   Europe
DSTEMU01     50    50      CL-Tem   AME: Chile (Temuco)               South America

# pool_sizes.tsv (extracto)
SRR10260013  200
DSTEMU01     100
```

¿Por qué en `pool_sizes.tsv` aparece el doble? Porque programas como `poolfstat` o `BayPass` piden el **número de cromosomas haploides** del pool: 100 moscas diploides = 200 copias de cada autosoma. Este tipo de detalle, si no se registra desde el inicio, es muy difícil de recuperar después.

</details>

---

## 2. Datos propios: desde el servicio de secuenciación hasta el clúster

Cuando enviamos muestras a un servicio de secuenciación, nos devuelven las lecturas en archivos **FASTQ comprimidos** (`.fastq.gz` o `.fq.gz`), normalmente dos por muestra cuando la secuenciación es *paired-end*:

```text
DSTEMU01_1.fq.gz   # lecturas R1 (forward)
DSTEMU01_2.fq.gz   # lecturas R2 (reverse)
```

### 2.1 Guardar los datos crudos

Los datos crudos son **irremplazables**: re-secuenciar cuesta dinero y, muchas veces, las muestras ya no existen. Por eso, antes de analizar cualquier cosa, los respaldamos. En nuestro caso, los RAW se guardan en **tres lugares distintos**:

1. Un servicio de almacenamiento en la **nube**.
2. Un **NAS** (*Network Attached Storage*) en el laboratorio.
3. Un **disco duro externo**.

Esto sigue la regla de respaldo **3-2-1**: 3 copias, en al menos 2 tipos de soporte, con al menos 1 fuera del lugar de trabajo. El clúster **no** es un lugar de respaldo: es un lugar de trabajo, y las cuentas (como las de este curso) se borran.

### 2.2 Llevar los datos al clúster

Para subir nuestros 12 archivos (6 pools × R1/R2) desde la nube al clúster usamos un script `sbatch` que descarga cada archivo con `curl`. Este es un extracto simplificado (las direcciones reales son privadas y no se incluyen):

```bash
#!/usr/bin/env bash
#SBATCH -J dl_droso
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH -t 96:00:00          # hasta 4 días: son muchos GB

RAW_DIR="${BASE}/RAW"
URLS_FILE="${RAW_DIR}/urls.txt"    # un enlace de descarga por línea (privado)

gz_ok () { gzip -t "$1" 2>/dev/null; }   # ¿el .gz está completo y sano?

while IFS= read -r url; do
  outname="$(basename "${url%%\?*}")"     # nombre del archivo a partir del enlace

  # Si ya existe y pasa la verificación, no se descarga de nuevo
  if [[ -f "${outname}" ]] && gz_ok "${outname}"; then
    echo "[SKIP] ${outname}"; continue
  fi

  # Descarga con reintentos; -C - reanuda una descarga cortada
  curl -L --retry 10 --retry-delay 5 -C - -o "${outname}.part" "${url}"

  # Solo se acepta el archivo si el gzip está íntegro
  gz_ok "${outname}.part" && mv "${outname}.part" "${outname}"
  sleep 2    # pausa para no saturar al servidor
done < "${URLS_FILE}"
```

Tres ideas importantes de este script:

- **Reanudar en vez de empezar de cero** (`curl -C -`): con archivos de 10–20 GB, una conexión que se corta al 90% no debería obligarnos a partir de nuevo.
- **Verificar la integridad** (`gzip -t`): un archivo puede "terminar de descargarse" y estar incompleto, o ser en realidad una página HTML de error con la extensión `.gz`. Si no lo verificamos, el error aparecerá días después, en el mapeo.
- **Poder re-ejecutar el script**: si algo falla, se vuelve a lanzar el mismo `sbatch` y solo descarga lo que falta.

<details>
<summary><strong>Buena práctica: sumas de verificación (MD5)</strong></summary>

Los servicios de secuenciación suelen entregar, junto con los FASTQ, un archivo `md5sum.txt` con una "huella digital" de cada archivo. Después de copiar los datos a cualquier lugar (NAS, disco, clúster) se puede verificar que las copias sean idénticas al original:

```bash
md5sum -c md5sum.txt
# DSTEMU01_1.fq.gz: OK
# DSTEMU01_2.fq.gz: OK
```

Si un solo bit cambió durante la copia, la huella será distinta y el comando mostrará `FAILED`.

</details>

---

## 3. Datos públicos: el Sequence Read Archive (SRA) de NCBI

Casi todas las revistas exigen que los datos de secuenciación se depositen en un repositorio público. El más usado es el **SRA** (*Sequence Read Archive*) del **NCBI** (*National Center for Biotechnology Information*, EE.UU.). Esto permite que cualquier persona pueda reutilizar esos datos, como hicimos nosotros con 30 poblaciones de otros estudios.

### 3.1 Cómo se organizan los datos en NCBI

Un estudio depositado en NCBI tiene una estructura jerárquica:

```text
BioProject   (PRJNA…)   el proyecto completo: objetivo, autores, todas sus muestras
  └── BioSample  (SAMN…)    una muestra biológica: especie, lugar, fecha de colecta…
        └── Experiment (SRX…)   cómo se secuenció: librería, plataforma, estrategia
              └── Run    (SRR…)   los datos en sí: las lecturas de una corrida
```

Los análisis se hacen con los **Runs** (`SRR`), que son los que descargamos.

### 3.2 Actividad: exploremos un Run en NCBI

Abran este enlace en el navegador: [**SRR10260013**](https://www.ncbi.nlm.nih.gov/search/all/?term=SRR10260013)

Luego entren al registro del Run: [https://www.ncbi.nlm.nih.gov/sra/SRR10260013](https://www.ncbi.nlm.nih.gov/sra/SRR10260013). Deberían encontrar algo como esto:

| Campo | Valor | ¿Qué significa? |
|:--|:--|:--|
| Library name | Pool_FR-Run | El pool de la Isla de La Reunión |
| Instrument | Illumina HiSeq 2500 | Plataforma de secuenciación |
| Strategy / Source | WGS / GENOMIC | Genoma completo, ADN genómico |
| Layout | PAIRED | Lecturas pareadas (R1 y R2) |
| Spots | 92,2 millones | Número de **pares** de lecturas |
| Bases | 23,1 Gbases | Total de nucleótidos secuenciados |
| Size | 11,5 GB | Tamaño de la descarga en formato `.sra` |

Desde esa misma página pueden navegar hacia arriba en la jerarquía:

- Experiment: `SRX6977906`
- BioSample: [SAMN13016644](https://www.ncbi.nlm.nih.gov/biosample/SAMN13016644/) (revisen qué metadatos de colecta tiene)
- BioProject: [PRJNA576997](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA576997/) (*Drosophila suzukii* Pool-Seq data, 22 pools de distintas regiones del mundo)

**Preguntas para explorar:**

1. Con los números de la tabla, ¿cuál es el largo aproximado de cada lectura? (Pista: bases ÷ spots ÷ 2.)
2. Si el genoma de *D. suzukii* mide ~282 Mb, ¿qué profundidad de cobertura esperarían para este pool?
3. Busquen alguno de estos otros Runs y comparen plataforma, largo de lectura y año:
   - [SRR10260017](https://www.ncbi.nlm.nih.gov/search/all/?term=SRR10260017) (China, Beijing)
   - [SRR10260033](https://www.ncbi.nlm.nih.gov/search/all/?term=SRR10260033) (Brasil, Porto Alegre)
   - [SRR24598921](https://www.ncbi.nlm.nih.gov/search/all/?term=SRR24598921) (Japón, Kanazawa)
   - [SRR29639537](https://www.ncbi.nlm.nih.gov/search/all/?term=SRR29639537) (Argentina, Chubut)
   - [SRR28145941](https://www.ncbi.nlm.nih.gov/search/all/?term=SRR28145941) (Portugal, Castelo de Paiva)
4. Los pools nuevos secuenciados en el paper de Camus están en el BioProject [PRJNA1032894](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1032894/). ¿Cuántas muestras tiene y de qué países son?

<details>
<summary><strong>Respuestas de referencia (preguntas 1 y 2)</strong></summary>

1. 23,1 × 10⁹ bases ÷ 92,2 × 10⁶ pares ÷ 2 lecturas por par ≈ **125 pb** por lectura (secuenciación 2 × 125 pb).
2. 23,1 × 10⁹ ÷ 282 × 10⁶ ≈ **82X** de cobertura bruta. Después de filtrar, mapear y quitar duplicados la cobertura efectiva es menor; en nuestra tabla de metadatos, la cobertura realizada en autosomas para este pool fue de ~79X.

</details>

### 3.3 Elegir varios Runs a la vez: el Run Selector

Cuando un proyecto tiene decenas de muestras, no las buscamos una por una. El **SRA Run Selector** muestra todos los Runs de un BioProject en una tabla con sus metadatos, permite filtrarlos y exportar:

- **Accession List**: un archivo de texto con un `SRR` por línea (así se construyó nuestro `sra_ids.txt`).
- **Metadata**: una tabla con la información de cada Run (de ahí sale parte de `sample_meta.tsv`).

Prueben con el proyecto del ejemplo: [Run Selector de PRJNA576997](https://www.ncbi.nlm.nih.gov/Traces/study/?acc=PRJNA576997)

```text
# sra_ids.txt (extracto): la lista que lee nuestro script de descarga
SRR10260013
SRR10260014
SRR10260015
SRR10260016
SRR10260017
...
```

**Comentario:** elegir qué muestras públicas usar es parte del diseño del estudio, no un trámite. En el paper de Camus, los autores revisaron cuidadosamente los datos públicos disponibles y **descartaron muestras contaminadas** (con ADN de otras especies de *Drosophila*) o **redundantes geográficamente**. Leer los metadatos y los papers originales antes de descargar ahorra mucho tiempo (y espacio en disco).

### 3.4 ¿En qué formato están los datos en NCBI?

En el SRA las lecturas **no** se guardan como FASTQ, sino en un formato propio, comprimido y binario: **`.sra`**. Esto permite a NCBI ahorrar espacio y servir los datos más rápido, pero significa que **no podemos usar un archivo `.sra` directamente** en FastQC, fastp o bwa-mem2. Hay que convertirlo.

<details>
<summary><strong>SRA Normalized vs SRA Lite</strong></summary>

NCBI ofrece hoy dos versiones de cada Run:

- **SRA Normalized**: conserva las calidades originales de cada base (*Phred scores*).
- **SRA Lite**: reemplaza las calidades por un valor genérico para ocupar menos espacio.

Para genómica de poblaciones, donde la calidad de cada base influye en el llamado de variantes, conviene asegurarse de trabajar con las calidades originales. En la página de cada Run (pestaña *Data access*) se puede ver qué versiones están disponibles.

</details>

---

## 4. De `.sra` a FASTQ en el clúster

La conversión se hace con **SRA Toolkit** (`sra-tools`), un conjunto de programas del propio NCBI que se instala fácilmente con conda. El proceso tiene dos pasos:

1. **`prefetch`**: descarga el archivo `.sra` desde NCBI.
2. **`fasterq-dump`**: convierte el `.sra` en archivos FASTQ (R1 y R2).

Después comprimimos los FASTQ con **`pigz`** (una versión de `gzip` que usa varios núcleos) para que queden igual a los que entrega un servicio de secuenciación.

```text
NCBI SRA ──prefetch──▶ SRR10260013.sra ──fasterq-dump──▶ SRR10260013_1.fastq ──pigz──▶ SRR10260013_1.fastq.gz
                                                        SRR10260013_2.fastq          SRR10260013_2.fastq.gz
```

### 4.1 El script de descarga

Este es un extracto comentado del script que usamos para descargar los 30 Runs (`sra_download.sbatch`). Lee `sra_ids.txt` y procesa los Runs **uno por uno**:

```bash
#!/bin/bash
#SBATCH -J sra_dl
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 120:00:00          # 5 días para 30 Runs

set -euo pipefail

RAW="${BASE}/RAW"                 # aquí quedan los FASTQ.gz finales
SRA_CACHE="${BASE}/SRA_cache"     # aquí quedan los .sra descargados
PROJ_TMP="${BASE}/TMP"            # carpeta temporal del proyecto
SRR_LIST="${RAW}/sra_ids.txt"
CPUS=${SLURM_CPUS_PER_TASK:-8}

conda activate dsuz.sra           # ambiente con sra-tools, pigz y seqkit

while read -r SRR; do
  R1="${RAW}/${SRR}_1.fastq.gz"
  R2="${RAW}/${SRR}_2.fastq.gz"

  # 0) Si ya están los FASTQ.gz, saltar este Run
  [[ -s "${R1}" && -s "${R2}" ]] && continue

  # 1) Descargar el .sra (con reintentos si NCBI no responde)
  prefetch "${SRR}" -O "${SRA_CACHE}"

  # 2) Convertir a FASTQ, separando R1 y R2
  JOB_TMP="${PROJ_TMP}/sra_${SRR}"
  mkdir -p "${JOB_TMP}"
  fasterq-dump "${SRR}" \
      --split-files \
      --threads "${CPUS}" \
      --temp "${JOB_TMP}" \
      -O "${RAW}"

  # 3) Comprimir con varios núcleos
  pigz -p "${CPUS}" "${RAW}/${SRR}_1.fastq"
  pigz -p "${CPUS}" "${RAW}/${SRR}_2.fastq"

  # 4) Contar lecturas (control: R1 y R2 deben tener el mismo número)
  zcat "${R1}" | awk 'END{print NR/4}'
  zcat "${R2}" | awk 'END{print NR/4}'

  rm -rf "${JOB_TMP}"
done < "${SRR_LIST}"
```

**Detalles que vale la pena notar:**

- `--split-files`: separa las lecturas pareadas en dos archivos (`_1` = R1, `_2` = R2), igual que los que entrega el servicio de secuenciación.
- `--temp`: `fasterq-dump` necesita **mucho espacio temporal** (aproximadamente el doble del tamaño final de los FASTQ). Si no se indica, usa el `/tmp` del nodo, que es pequeño y compartido, y el trabajo falla por falta de espacio. Por eso usamos una carpeta TMP propia, como vimos en la presentación.
- **Uno por uno y con reintentos**: los servidores de NCBI limitan las descargas simultáneas y a veces fallan. Descargar 30 Runs en paralelo suele terminar en errores; en secuencia, con reintentos y pausas, el script avanza solo durante días.
- `awk 'END{print NR/4}'`: cada lectura en un FASTQ ocupa **4 líneas**, así que número de líneas ÷ 4 = número de lecturas. Si R1 y R2 no tienen el mismo número de lecturas, la conversión quedó incompleta.

### 4.2 ¿Cuánto espacio se necesita?

Para el Run de ejemplo, de forma aproximada:

| Etapa | Archivo(s) | Tamaño aproximado |
|:--|:--|:--:|
| Descarga | `SRR10260013.sra` | ~11,5 GB |
| Conversión (sin comprimir) | `_1.fastq` + `_2.fastq` | ~50–60 GB |
| Espacio temporal durante la conversión | carpeta `--temp` | hasta ~2× lo anterior |
| Final comprimido | `_1.fastq.gz` + `_2.fastq.gz` | ~15 GB |

Multiplicado por 30 Runs, el proyecto necesitó **varios cientos de GB** solo para tener las lecturas crudas listas, y más de **1 TB de espacio de trabajo** durante la conversión. Por eso en el curso trabajamos con un subconjunto pequeño de los datos.

<details>
<summary><strong>Repaso: ¿qué hay dentro de un archivo FASTQ?</strong></summary>

Cada lectura ocupa 4 líneas:

```text
@SRR10260013.1 1 length=125                       ← 1. identificador de la lectura
GATTTGGGGTTCAAAGCAGTATCGATCAAATAGTAAATCCATTTG...  ← 2. secuencia
+                                                ← 3. separador
IIIIIHHHHGGGGFFFFEEEE@@@@???>>>>====<<<<;;;;...   ← 4. calidad de cada base (Phred, codificada en ASCII)
```

La línea 4 tiene un carácter por cada base de la línea 2. Cada carácter representa la probabilidad de que esa base esté mal leída: por ejemplo, `I` corresponde a Q40 (1 error en 10.000) y `5` a Q20 (1 error en 100). Esta información es la que revisaremos con FastQC y usaremos para limpiar las lecturas con fastp.

</details>

Una vez terminado este proceso, los FASTQ públicos son **equivalentes** a los propios y siguen exactamente el mismo camino: control de calidad, limpieza, mapeo y llamado de variantes (sesiones del lunes en la tarde y del martes).

---

## 5. El genoma de referencia y sus archivos complementarios

Para mapear lecturas cortas necesitamos un **genoma de referencia**: la secuencia ensamblada de un individuo (o una cepa) de la especie, contra la cual alinearemos cada lectura.

### 5.1 La referencia de *D. suzukii*

Una de las contribuciones del paper de Camus fue precisamente un **nuevo ensamblaje a nivel de cromosomas**, obtenido con lecturas largas (PacBio HiFi) y datos Hi-C a partir de **machos** de una cepa endogámica de origen japonés. Las referencias anteriores provenían de hembras de poblaciones invasoras (EE.UU. y Europa) y estaban más fragmentadas.

Exploren su página en NCBI: [**GCF_043229965.1**](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_043229965.1/)

| Característica | Valor |
|:--|:--|
| Nombre del ensamblaje | CBGP_Dsuzu_IsoJpt1.0 (en el paper: `dsu_isojap1.0`) |
| Tamaño total | ~282 Mb |
| Número de secuencias | 54 |
| Scaffold N50 | ~32,7 Mb |
| Completitud (BUSCO, Diptera) | ~99% |
| Anotación | NCBI RefSeq (genes, transcritos, proteínas) |

Para nuestro estudio, descargamos la referencia desde esa página y la subimos manualmente al clúster.

<details>
<summary><strong>GCA vs GCF: dos códigos para el mismo genoma</strong></summary>

- **GCA_** (GenBank): el ensamblaje tal como lo depositaron sus autores.
- **GCF_** (RefSeq): la copia curada por NCBI, que normalmente incluye la **anotación** de NCBI (dónde están los genes).

Para *D. suzukii* existen `GCA_043229965.1` y `GCF_043229965.1`: misma secuencia, pero **distintos nombres de cromosomas**. En la versión RefSeq los cromosomas se llaman `NC_…` y los scaffolds sin ubicar `NW_…`. Por eso en los talleres verán nombres como `chrNC_092080.1`: es un cromosoma de la versión RefSeq, al que le agregamos el prefijo `chr`.

Esto es importante: **una referencia y su anotación deben tener los mismos nombres de cromosomas**. Mezclar un FASTA de GCA con un GFF de GCF es un error clásico.

</details>

### 5.2 ¿Qué se descarga?

Desde la página del genoma, el botón **Download** permite elegir qué archivos bajar. Los más importantes son:

| Archivo | Contenido | ¿Para qué lo usaremos? |
|:--|:--|:--|
| `*_genomic.fna` | Secuencia del genoma (FASTA) | Mapeo y llamado de variantes |
| `genomic.gff` / `genomic.gtf` | Anotación: posición de genes, exones, etc. | Saber en qué gen cae un SNP (por ejemplo, en GEA el viernes) |
| `protein.faa` | Secuencias de proteínas | Anotación funcional, ortología |
| `sequence_report` | Tabla con nombre, largo y tipo de cada secuencia | Saber cuáles son cromosomas y cuáles scaffolds |

Lo mismo se puede hacer desde la terminal del clúster con la herramienta **NCBI Datasets**:

```bash
# (Solo como referencia, no es necesario correrlo)
datasets download genome accession GCF_043229965.1 \
    --include genome,gff3,gtf,protein,seq-report \
    --filename dsuzukii_GCF_043229965.1.zip
unzip dsuzukii_GCF_043229965.1.zip -d REF_raw/
```

### 5.3 Archivos complementarios: mitocondria y *Wolbachia*

Cuando secuenciamos el genoma completo de una mosca, no solo leemos su ADN nuclear. También aparecen lecturas de:

- **La mitocondria**, que tiene su propio genoma pequeño (~16 kb) y está presente en cientos de copias por célula.
- **Endosimbiontes** como la bacteria ***Wolbachia***, que vive dentro de las células de muchos insectos.

Si la referencia solo tiene el genoma nuclear, esas lecturas intentarán alinearse "a la fuerza" en algún lugar del genoma nuclear y generarán **variantes falsas**. Por eso, siguiendo a Camus *et al.*, construimos una **referencia combinada**:

| Componente | Fuente en NCBI | Nombre en nuestra referencia |
|:--|:--|:--|
| Genoma nuclear de *D. suzukii* | [GCF_043229965.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_043229965.1/) | `chrNC_…`, `chrNW_…` |
| Mitogenoma de *D. suzukii* | [KU588141](https://www.ncbi.nlm.nih.gov/nuccore/KU588141) | `mito` |
| *Wolbachia* (cepa wRi, cercana a la de *D. suzukii*) | [GCA_000022285](https://www.ncbi.nlm.nih.gov/search/all/?term=GCA_000022285) | `wSuz_NC_012416.1` |

El resultado es el archivo `Ds_combined.fa`, que es la referencia que usan los scripts de mapeo del martes. Las lecturas mitocondriales y de *Wolbachia* se alinean a "su" secuencia, y luego simplemente **excluimos** esas secuencias al llamar variantes.

### 5.4 Construir la referencia combinada

El proceso es el mismo para cualquier especie. Este es un extracto adaptado del script que usamos (`build_refs.sbatch`):

```bash
#!/usr/bin/env bash
#SBATCH -J build_refs
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 02:00:00

set -euo pipefail
cd "${BASE}/REF"

NUC_ORIG="GCF_043229965.1_genomic.fna"   # genoma nuclear (NCBI)
MT_DNA="Dsuz_mito_KU588141.fa"            # mitogenoma (NCBI)
WOLB="Wolbachia_wRi.fa"                   # Wolbachia (NCBI)

# 1) Nuclear: dejar solo el primer "token" del encabezado y agregar el prefijo chr
#    ">NC_092080.1 Drosophila suzukii strain ... chromosome 2L"  →  ">chrNC_092080.1"
awk 'BEGIN{RS=">"; ORS=""} NR>1 {
       n=split($0, L, "\n"); split(L[1], a, " ")
       print ">chr" a[1] "\n"
       for (i=2; i<=n; i++) print L[i] "\n"
     }' "${NUC_ORIG}" > Ds_nuclear.fa

# 2) Mitogenoma con un nombre simple
awk 'NR==1{print ">mito"; next} {print}' "${MT_DNA}" > Ds_mito.fa

# 3) Unir todo en una sola referencia
cat Ds_nuclear.fa Ds_mito.fa "${WOLB}" > Ds_combined.fa

# 4) Validación: no puede haber nombres de secuencias repetidos
N_IDS=$(grep -c '^>' Ds_combined.fa)
N_UNIQ=$(grep '^>' Ds_combined.fa | sort -u | wc -l)
[[ "${N_IDS}" -eq "${N_UNIQ}" ]] || { echo "[ERROR] IDs duplicados"; exit 1; }

# 5) Índices que necesitan los programas
bwa-mem2 index Ds_combined.fa                                       # para el mapeo
samtools faidx Ds_combined.fa                                       # .fai: nombre y largo de cada secuencia
picard CreateSequenceDictionary R=Ds_combined.fa O=Ds_combined.dict # .dict: lo piden Picard y GATK
```

**¿Por qué simplificar los encabezados?** En el FASTA descargado, cada encabezado tiene el código y una descripción larga con espacios. Muchos programas cortan el nombre en el primer espacio, otros no, y eso genera errores difíciles de detectar. Un nombre corto, sin espacios y único para cada secuencia evita esos problemas en todo el pipeline.

**¿Y los índices?** Son archivos auxiliares que permiten a los programas encontrar rápidamente cualquier posición del genoma sin leerlo completo. Se construyen **una sola vez** por referencia (en el taller del martes verán que `bwa-mem2 index` toma unos segundos con un cromosoma, pero bastante más con el genoma completo).

### 5.5 Ordenar la referencia: ¿qué es cada secuencia?

No todas las secuencias de la referencia se analizan igual. Los autosomas, los cromosomas sexuales, los scaffolds sin ubicar, la mitocondria y *Wolbachia* tienen herencias y coberturas distintas, y en Pool-seq se analizan por separado (por ejemplo, el cromosoma X está en una sola copia en los machos). Por eso, después de construir la referencia, generamos **listas de nombres** para cada categoría a partir del archivo `.fai`:

```bash
FAI=Ds_combined.fa.fai
IDX=indices
mkdir -p "${IDX}"

cut -f1 "${FAI}" > "${IDX}/all.contigs"                       # todas las secuencias

printf "chrNC_092080.1\nchrNC_092081.1\nchrNC_092082.1\nchrNC_092083.1\n" \
    > "${IDX}/autosomes.strict.names"                         # autosomas
echo "chrNC_092084.1" > "${IDX}/sexX.strict.names"            # cromosoma X
echo "chrNC_092085.1" > "${IDX}/sexY.strict.names"            # cromosoma Y
grep -E '^chrNW_' "${IDX}/all.contigs" > "${IDX}/unplaced.scaffolds.names"   # scaffolds sin ubicar
echo "mito" > "${IDX}/mito.names"                             # mitocondria

# Reporte
for f in "${IDX}"/*.names; do printf "%-35s %5d\n" "$f" "$(wc -l < "$f")"; done
```

¿De dónde sabemos qué `NC_` corresponde a cada cromosoma? Del **sequence report** de NCBI (sección 5.2), que indica para cada secuencia su nombre de cromosoma, su largo y si es un cromosoma ensamblado o un scaffold sin ubicar.

Estas listas se usan durante todo el pipeline: para calcular la cobertura por tipo de cromosoma (`mosdepth`), para llamar variantes solo en las regiones de interés (`freebayes`) y para separar los VCF de autosomas y del X (`bcftools`).

---

## 6. Otras bases de datos

En este curso usamos solo NCBI, pero vale la pena conocer las demás:

- **ENA** (*European Nucleotide Archive*, EMBL-EBI) y **DDBJ** (*DNA Data Bank of Japan*): junto con NCBI forman la **INSDC** y se sincronizan entre sí, así que un `SRR` también se encuentra en ENA (donde además se pueden descargar los FASTQ.gz directamente).
- **Ensembl / Ensembl Metazoa**: genomas de referencia con anotaciones propias y herramientas de comparación entre especies. La referencia de *D. suzukii* también está disponible ahí.
- **FlyBase**: base de datos especializada en *Drosophila* (genes, funciones, ortólogos de *D. melanogaster*).
- **Dryad, Zenodo, Figshare**: repositorios para datos derivados (VCF, tablas, scripts) que acompañan a los papers.

---

## 7. Resumen y lista de verificación

Al terminar esta etapa de un proyecto real, deberíamos tener:

- [ ] Lecturas crudas propias **respaldadas en al menos tres lugares** y con su `md5sum`.
- [ ] Lista de Runs públicos (`sra_ids.txt`) con la justificación de cuáles se incluyeron y cuáles no.
- [ ] Tabla de **metadatos** de todas las muestras (origen, tamaño del pool, región, etc.).
- [ ] FASTQ.gz pareados (`_1` y `_2`) de todas las muestras, con su conteo de lecturas.
- [ ] Referencia combinada (nuclear + mito + simbionte) con sus **índices**.
- [ ] Anotación (GFF/GTF) con los **mismos nombres de cromosomas** que la referencia.
- [ ] Listas de autosomas, X, Y, scaffolds y mitocondria.
- [ ] Los **scripts** usados en cada paso, con las versiones de los programas (y la versión exacta de la referencia: `GCF_043229965.1`).

Con todo esto listo comienza el análisis propiamente tal, que es lo que haremos a partir de ahora con un subconjunto de estos datos: **control de calidad y limpieza de lecturas**.

<details>
<summary><strong>Glosario de esta sesión</strong></summary>

- **NCBI**: *National Center for Biotechnology Information*. Centro de EE.UU. que mantiene GenBank, SRA, PubMed y otras bases de datos.
- **SRA**: *Sequence Read Archive*. Repositorio de lecturas crudas de secuenciación.
- **BioProject (PRJNA…)**: registro de un proyecto de investigación y todas sus muestras.
- **BioSample (SAMN…)**: registro de una muestra biológica con sus metadatos.
- **Experiment (SRX…)**: descripción de cómo se preparó y secuenció una librería.
- **Run (SRR…)**: los datos de secuenciación de una corrida; es lo que se descarga.
- **`.sra`**: formato binario comprimido en que NCBI almacena las lecturas.
- **SRA Toolkit**: programas del NCBI para descargar (`prefetch`) y convertir (`fasterq-dump`) datos del SRA.
- **FASTQ**: formato de texto con la secuencia y la calidad de cada lectura (4 líneas por lectura).
- **Paired-end**: secuenciación de ambos extremos de cada fragmento de ADN (archivos R1 y R2).
- **Spot**: en el SRA, un par de lecturas (R1 + R2) en datos *paired-end*.
- **FASTA**: formato de texto con secuencias (encabezado `>` + secuencia), usado para referencias.
- **Ensamblaje (assembly)**: reconstrucción de la secuencia de un genoma a partir de lecturas.
- **Scaffold / contig**: fragmentos de un ensamblaje; un cromosoma completo es el caso ideal.
- **N50**: largo tal que las secuencias de ese tamaño o mayores suman la mitad del ensamblaje; mientras más alto, más continuo el ensamblaje.
- **BUSCO**: medida de completitud de un ensamblaje según genes que deberían estar en una copia.
- **GenBank (GCA) / RefSeq (GCF)**: versión depositada por los autores / versión curada y anotada por NCBI.
- **GFF / GTF**: formatos de anotación (posición de genes, exones, etc.).
- **Índice**: archivos auxiliares que permiten acceder rápidamente a cualquier posición de la referencia (`.fai`, `.dict`, índices de bwa-mem2).
- **Regla 3-2-1**: 3 copias de los datos, en 2 tipos de soporte, 1 fuera del lugar de trabajo.
- **MD5**: "huella digital" de un archivo para verificar que una copia sea idéntica al original.

</details>
