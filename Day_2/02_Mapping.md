# Mapeo

Una vez que las lecturas han sido limpiadas mediante trimming, el siguiente paso del pipeline es el **mapeo** (alignment) contra un genoma de referencia. El objetivo del mapeo es determinar en qué posición del genoma se originó cada lectura, permitiendo luego estimar cobertura, detectar variantes y realizar análisis poblacionales.

En este curso utilizaremos **BWA-MEM2** ([Vasimuddin et al., 2019](https://dx.doi.org/10.1109/IPDPS.2019.00041)), una versión optimizada del algoritmo BWA-MEM ([Li & Durbin, 2009](https://doi.org/10.1093/bioinformatics/btp324)), diseñada para ser más rápida y eficiente en datasets grandes como WGS. BWA-MEM2 es actualmente una de las herramientas estándar para mapeo de lecturas Illumina paired-end.

### ¿Qué hace el mapeo?

El mapeo consiste en comparar cada lectura trimeada con el genoma de referencia y encontrar la región donde encaja mejor, permitiendo cierto número de mismatches e indels. El resultado es un archivo que indica, para cada lectura:
- a qué cromosoma o contig mapea
- en qué posición
- con qué orientación
- con qué calidad de alineamiento

Esta información se almacena en archivos SAM/BAM, que serán la base de todos los análisis posteriores.

---
## Genoma de referencia

El genoma de referencia es un componente central en los análisis genómicos, ya que actúa como el marco sobre el cual se alinean las lecturas y se interpretan los datos de secuenciación. La calidad, completitud y anotación de la referencia influyen directamente en la precisión del mapeo, en la estimación de cobertura y en la detección de variantes. 

En el caso de *Drosophila suzukii*, se trata de una especie intensamente estudiada, por lo que dispone de genomas de referencia de muy alta calidad, los cuales han sido actualizados y mejorados de manera continua a lo largo de los años. Existen múltiples referencias disponibles públicamente que podemos ver en [**NCBI**](https://www.ncbi.nlm.nih.gov/datasets/genome/?taxon=28584), reflejando avances en tecnologías de secuenciación y ensamble. 

En este taller usaremos el actual genoma de referencia de la especie ([RefSeq de la especie](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_043229965.1/)) que corresponde al reportado por [Camus et al. (2025)](https://doi.org/10.1111/mec.70192). Sin embargo, para que los análisis sean computacionalmente manejables y adecuados al contexto docente, trabajaremos únicamente con el primer autosoma del genoma de referencia, lo que permitirá ilustrar todos los pasos del pipeline sin sacrificar claridad conceptual. 

---
## 1. BWA-MEM2 (Burrows-Wheeler Aligner)

Si están comenzando una sesión nueva (por ejemplo, al inicio del día), primero deben pedir recursos en el nodo del curso. La instalación del ambiente y el indexado de la referencia los haremos en el nodo de cómputo, no en el nodo login:

```bash
srun --partition=mi100 --reservation=mi100_genom --nodes=1 --cpus-per-task=4 --time=04:00:00 --mem=8G --pty bash
```

Para evitar conflictos instalaremos los software para el mapeo dentro de un ambiente conda específico. En este caso, utilizaremos Miniconda provista como módulo por el cluster. Primero, cargamos el módulo de Miniconda:

```bash
# Nos aseguramos de desactivar el ambiente de fastp
conda deactivate

# No olviden purgar los módulos anteriores
module purge

# Ahora cargamos el módulo que nos interesa
module load miniconda3/24.7.1-zen4-5
source "$(conda info --base)/etc/profile.d/conda.sh"   # habilita "conda activate" (ver Day02_01)
```

Luego, creamos un nuevo ambiente llamado `droso_map` y, a la vez, instalaremos los softwares:

```bash
conda create -n droso_map \
  -c bioconda \
  -c conda-forge \
  bwa-mem2 \
  samtools \
  picard \
  mosdepth \
  bedtools \
  bcftools
```

A continuación, activamos el ambiente recién creado:

```bash
conda activate droso_map
```

<details>
<summary><strong>Si no pudieron crear o activar el ambiente</strong></summary>

Si `conda activate` responde que primero deben ejecutar `conda init`, **no lo ejecuten** (modifica de forma permanente su `~/.bashrc`; ver Day02_01). En su lugar, habiliten conda solo para esta sesión y vuelvan a activar el ambiente:

```bash
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate droso_map
```

Si la instalación falla o tarda demasiado, pueden usar el ambiente que ya está instalado en la cuenta `student24`, indicando su ruta completa:

```bash
conda activate /home/courses/student24/.conda/envs/droso_map
```

**Ojo:** el script de mapeo (`bwa_droso.sbatch`) activa el ambiente por su nombre (`conda activate droso_map`). Si usan el ambiente de `student24`, cambien esa línea del script por la ruta completa de arriba.

</details>


### 1.1 Preparación del genoma de referencia

Antes de mapear, el genoma de referencia debe ser indexado. El indexado genera estructuras auxiliares que permiten a BWA buscar coincidencias de manera mucho más rápida y eficiente. Este paso se realiza una sola vez por referencia.

```bash
cd /home/courses/$USER/Day02/REF

bwa-mem2 index Dsuzukii.chrNC_092080.1.fa
samtools faidx Dsuzukii.chrNC_092080.1.fa
```

Tras estos comandos se crean varios archivos adicionales junto al FASTA original. Revisémoslos:

```bash
ls -lh /home/courses/$USER/Day02/REF
```

| Archivo | Lo crea | ¿Qué contiene? |
|:--|:--|:--|
| `.fa` | (original) | La secuencia de referencia en formato FASTA: un encabezado `>` con el nombre del cromosoma y luego la secuencia. Es lo único que descargamos; todo lo demás se genera a partir de él. |
| `.fa.pac` | `bwa-mem2 index` | La secuencia "empaquetada": cada base guardada en 2 bits (A=00, C=01, G=10, T=11) en lugar de 1 byte, por lo que ocupa ~4 veces menos que el FASTA. |
| `.fa.ann` | `bwa-mem2 index` | Anotación de las secuencias: nombre, largo y posición de inicio de cada cromosoma o scaffold dentro de la secuencia empaquetada. Así el mapeador sabe a qué cromosoma pertenece cada coordenada. |
| `.fa.amb` | `bwa-mem2 index` | Posiciones de las bases ambiguas (`N` u otras letras distintas de A, C, G, T), que no caben en 2 bits y se guardan aparte. |
| `.fa.0123` | `bwa-mem2 index` | La secuencia de ambas hebras codificada como números (0, 1, 2, 3), que bwa-mem2 usa para comparar rápidamente las lecturas con la referencia. |
| `.fa.bwt.2bit.64` | `bwa-mem2 index` | El **índice FM**: la transformada de Burrows-Wheeler (BWT) de la referencia junto con su arreglo de sufijos. Es el archivo central y el más grande; permite encontrar dónde aparece cualquier secuencia corta en el genoma sin recorrerlo completo. |
| `.fa.fai` | `samtools faidx` | Índice de texto con una línea por secuencia: nombre, largo, posición en el archivo y largo de las líneas. Permite extraer cualquier región (por ejemplo `samtools faidx Dsuzukii.chrNC_092080.1.fa chrNC_092080.1:1000-2000`) sin leer todo el FASTA. Lo usan samtools, FreeBayes, bcftools y otros programas. |

Por ejemplo, nuestro `.fai` tiene una sola línea, porque la referencia del curso tiene un solo cromosoma:

```bash
cat Dsuzukii.chrNC_092080.1.fa.fai
# chrNC_092080.1	26650000	16	80	81
```

| Columna | Valor | Significado |
|:--|:--|:--|
| 1 | `chrNC_092080.1` | Nombre de la secuencia (el texto del encabezado `>` hasta el primer espacio). |
| 2 | `26650000` | Largo de la secuencia: 26,65 Mb. |
| 3 | `16` | Posición (en bytes) donde empieza la secuencia dentro del archivo: el encabezado `>chrNC_092080.1` más el salto de línea ocupan 16 caracteres. |
| 4 | `80` | Número de bases por línea en el FASTA. |
| 5 | `81` | Número de bytes por línea: las 80 bases más el salto de línea. |

Con estos números, samtools puede calcular directamente en qué byte del archivo está cualquier posición del cromosoma y saltar hasta ahí, sin leer todo lo anterior. Por eso también es importante que todas las líneas del FASTA tengan el mismo largo: si no, `samtools faidx` reclama.

**Importante:** todos estos archivos deben estar en la **misma carpeta** y con el **mismo nombre base** que el FASTA. Al mapear solo indicamos `Dsuzukii.chrNC_092080.1.fa`, y bwa-mem2 busca automáticamente los demás. Si se modifica el FASTA (por ejemplo, se cambia el nombre de un cromosoma), hay que volver a indexar.

<details>
<summary><strong>¿Por qué indexar? La idea del índice FM</strong></summary>

Buscar dónde cae cada lectura recorriendo el genoma letra por letra sería imposible: tenemos millones de lecturas y un genoma de cientos de millones de bases. El índice funciona como el **índice alfabético de un libro**: en lugar de leer el libro entero para encontrar una palabra, se busca en el índice y se va directo a la página.

La transformada de Burrows-Wheeler reordena la secuencia del genoma de manera que las subsecuencias iguales quedan juntas, y además se comprime muy bien. Con ella, bwa-mem2 encuentra todas las posiciones donde aparece un fragmento de la lectura (una "semilla") en un tiempo que depende del largo de la semilla y no del tamaño del genoma. Luego extiende esas semillas para alinear la lectura completa, permitiendo diferencias (SNPs, errores) e indels.

Construir el índice toma tiempo y memoria (con un solo cromosoma son segundos; con el genoma completo de *D. suzukii*, varios minutos), pero se hace **una sola vez** y se reutiliza para mapear todas las muestras.

</details>

### 1.2 Script de BWA-MEM2

Ahora podemos mapear o alinear nuestros reads a la referencia, lo que después nos permitirá buscar variantes. Este paso es bastante demandante computacionalmente y es recomendable correrlo usarlo un script `sbatch`. En el directorio `Day02`→`scripts` está el documento `bwa_droso.sbatch` que contiene las instrucciones para el mapeo. Primero, para ganar tiempo, lo lanzaremos como trabajo al clúster y después explicaremos su contenido.

```bash
cd /home/courses/$USER/Day02/scripts

# Veamos el contenido del directorio
ls

# Lancemos el trabajo
sbatch bwa_droso.sbatch
```

Por defecto, el script mapea la muestra `DSTEMU01`. Si quisiéramos mapear otra muestra, basta con indicar su nombre después del script, por ejemplo: `sbatch bwa_droso.sbatch SRR10260014`.

Ahora analicemos el detalle del script, la primera sección es la **cabecera y configuración del entorno**. Esta parte le indica al sistema operativo y al gestor de tareas (SLURM) cómo debe ejecutarse el script y qué recursos necesita.

```bash
#!/usr/bin/env bash
#SBATCH -J Ds_map
#SBATCH -p mi100
#SBATCH --reservation=mi100_genom
#SBATCH -c 4
#SBATCH --mem=12G
#SBATCH -t 01:00:00
#SBATCH -o /home/courses/%u/Day02/LOGS/Ds_map_%j.out
#SBATCH -e /home/courses/%u/Day02/LOGS/Ds_map_%j.err

set -euo pipefail
```

El detalle de las instrucciones a SLURM es el siguiente:
- `#SBATCH -J Ds_map`: Asigna un nombre al trabajo (Job Name).
- `#SBATCH -p mi100`: Indica la partición. En Leftraru, para el curso usamos la partición `mi100`.
- `#SBATCH --reservation=mi100_genom`: Indica la reserva que el NLHPC creó para el curso (el nodo `gn003`, que compartimos entre todas y todos).
- `#SBATCH -c 4`: Solicita 4 núcleos de CPU (cores). Como el mapeo es una tarea computacionalmente pesada, usamos paralelismo para acelerar el proceso.
- `#SBATCH --mem=12G`: Reserva 12 G de memoria RAM. Este valor debe ser mayor a lo que consumen las herramientas para evitar el *error Out Of Memory* (**OOM**).
- `#SBATCH -t 01:00:00`: Define el tiempo máximo de ejecución (1 hora).
- `#SBATCH -o .../Ds_map_%j.out`: Define la ruta del archivo donde se guardará la salida estándar (lo que se vería en pantalla si corriesen el análisis sin SLURM). El símbolo %j se reemplaza automáticamente por el ID único del trabajo.
- `#SBATCH -e .../Ds_map_%j.err`: Define la ruta para el archivo de errores.
- `set -euo pipefail`: Esta línea es útil en bioinformática para evitar resultados silenciosamente erróneos (aunque no es obligatorio incluirla). Lo que detalla es lo siguiente:
	- `-e` (errexit): El script se detiene inmediatamente si cualquier comando falla (devuelve un error). Evita que el script siga corriendo si, por ejemplo, no encuentra los archivos del genoma de referencia.
	- `-u` (nounset): El script falla si se intenta usar una variable que no ha sido definida. Muy útil para detectar errores de tilde u ortográficos. (Los scripts internos de conda no cumplen esta regla, por eso más adelante la desactivamos solo mientras activamos el ambiente, con `set +u` y `set -u`.)
	- `-o pipefail`: Normalmente, en una cadena de comandos (instrucción1 | instrucción2), solo importa si el último comando falla. Con esta opción, si cualquiera de los comandos en la cadena falla (por ejemplo, si `bwa-mem2` se cae pero `samtools` sigue esperando), el script se detiene por completo.

Es importante notar que en las rutas de los archivos `.out` y `.err`, en vez de designar a un usuario (como `/student24/` u otro) se usó la variable `%u`, que es la notación estándar de SLURM para identificar al usuario. Es importante mencionar que esta notación es para SLURM, más adelante en el script usaremos la notación para Bash.

Vamos con la segunda sección de **definición de rutas y organización**. En esta parte definimos las variables de entorno que el script utilizará. En bioinformática, usar variables en lugar de rutas fijas ("hardcoded") es una buena práctica fundamental porque permite que el script sea reproducible, fácil de leer y rápido de adaptar a otros proyectos.

```bash
ID="${1:-DSTEMU01}"
BASE="/home/courses/${USER}/Day02"
R1="${BASE}/CLEAN/${ID}_1.clean.fq.gz"
R2="${BASE}/CLEAN/${ID}_2.clean.fq.gz"
REF="${BASE}/REF/Dsuzukii.chrNC_092080.1.fa"

OUT_BAM="${BASE}/MAP/bam"
OUT_STATS="${BASE}/MAP/stats"
TMP="${BASE}/TMP/${ID}"

mkdir -p "${OUT_BAM}" "${OUT_STATS}" "${TMP}" "${BASE}/LOGS"

# Chequeos previos: si falta algo, el script se detiene con un mensaje claro
for f in "${R1}" "${R2}" "${REF}" "${REF}.bwt.2bit.64" "${REF}.fai"; do
  [[ -f "$f" ]] || { echo "[ERROR] No encuentro: $f" >&2; exit 1; }
done
```

El detalle de esta organización es el siguiente:
- `ID="${1:-DSTEMU01}"`: Establece el identificador único de la muestra. `$1` es el primer argumento que escribimos después del script (por ejemplo `sbatch bwa_droso.sbatch SRR10260014`); si no escribimos nada, se usa `DSTEMU01` por defecto. Este nombre se usará para nombrar todos los archivos de entrada y de salida, manteniendo la trazabilidad de los datos.
- `BASE="/home/courses/${USER}/Day02"`: Aquí definimos la carpeta raíz del trabajo. Noten el uso de `${USER}`; esta es una variable de entorno de Bash que identifica automáticamente el nombre del usuario que está ejecutando el script. A diferencia del `%u` de SLURM, esta notación se usa dentro del cuerpo del script.
- `R1` y `R2`: Son las rutas a los archivos de lecturas limpias, es decir, ya trimeadas con fastp (Forward y Reverse). Al construir la ruta usando la variable `${BASE}`, nos aseguramos de que el script sea consistente.
- `REF`: Indica la ubicación exacta del genoma de referencia de *Drosophila suzukii*. Como vimos antes, este archivo ya debe estar indexado para que bwa-mem2 pueda trabajar. No olviden que estamos trabajando solo con un cromosoma.
- `OUT_BAM`, `OUT_STATS` y `TMP`: Definimos dónde queremos guardar los resultados finales (BAM), algunas estadísticas de calidad del mapeo y dónde se guardarán los archivos temporales (TMP). Usar una carpeta temporal es clave para no llenar de archivos intermedios nuestro espacio de trabajo principal.
- `mkdir -p ...`: Este comando crea las carpetas necesarias. El parámetro `-p` (parents) es muy útil porque:
	- Crea carpetas anidadas si no existen.
	- Si la carpeta ya existe, no arroja ningún error y continúa con el script.
- Chequeos previos (`for f in ...`): revisan que existan las lecturas, la referencia y sus índices antes de empezar. Si falta alguno, el script se detiene de inmediato con un mensaje claro en el archivo `.err`, en lugar de fallar más adelante con un error difícil de interpretar.

Al organizar el script de esta manera, si el día de mañana queremos procesar una muestra distinta, solo necesitamos cambiar el valor de la variable ID al principio del documento, y todo el resto del pipeline se actualizará automáticamente.

Sección **carga de ambiente y gestión de software**. En esta sección preparamos el entorno de software. En un clúster de alto rendimiento, conviven cientos de programas y versiones distintas. Por ello, es recomendable limpiar el entorno y cargar exactamente las herramientas que necesitamos para asegurar que nuestro análisis sea reproducible.

```bash
module purge
module load miniconda3/24.7.1-zen4-5
source "$(conda info --base)/etc/profile.d/conda.sh"
set +u
conda activate droso_map
set -u
```

El detalle de la carga de herramientas es el siguiente:
- `module purge`: Limpia todos los módulos cargados previamente en la sesión. Esto garantiza que no existan conflictos entre diferentes softwares que el sistema pueda tener activos por defecto.
- `module load miniconda3/24.7.1-zen4-5`: Carga el gestor de paquetes Miniconda en una versión optimizada para la arquitectura de los procesadores del clúster (Zen 4). Miniconda nos permite gestionar ambientes virtuales aislados.
- `source "$(conda info --base)/etc/profile.d/conda.sh"`: Sirve para inicializar las funciones de Conda dentro del script de Bash. Sin esta instrucción, el comando "activate" podría no ser reconocido por el sistema cuando corre de forma automática en SLURM.
- `set +u` / `set -u`: desactivan y vuelven a activar la regla `-u` solo mientras se activa el ambiente, porque los scripts internos de conda usan variables no definidas y harían fallar nuestro script.
- `conda activate droso_map`: Activa el ambiente virtual específico del curso. En este ambiente ya están pre-instaladas todas las herramientas necesarias (bwa-mem2, samtools, picard).

Sección **configuración de hilos y memoria**, en esta etapa del script vinculamos los recursos que le pedimos a SLURM hacia las herramientas de software específicas. Es un paso crítico porque establecemos (y limitamos) la cantidad de recursos que efectivamente los programas usarán. Nosotros debemos indicarle a los programas la cantidad de recursos que nos asignó el clúster para evitar que intenten usar más de lo disponible y el sistema detenga el proceso.

```bash
THREADS=4
SORT_THREADS=2
MEM_SORT="1G"
MEM_JAVA="6g"
```

El detalle de la gestión de recursos es el siguiente:
- `THREADS=4`: Establece el número de hilos de ejecución de bwa-mem2. Este valor coincide con los 4 núcleos solicitados en la cabecera del script (`#SBATCH -c 4`).
- `SORT_THREADS=2`: Hilos para `samtools sort`. En la "tubería" que veremos a continuación, bwa-mem2, samtools view y samtools sort corren **al mismo tiempo**, así que si a cada uno le diéramos 4 hilos estaríamos usando más núcleos de los que pedimos. Por eso bwa-mem2 usa 4 (es el que más trabaja), samtools sort 2 y samtools view 1.
- `MEM_SORT="1G"`: Define la cantidad de memoria RAM que utilizará el comando samtools sort para ordenar las secuencias mapeadas. Es muy importante entender que samtools asigna esta memoria por cada hilo. Con 2 hilos, el programa usará un máximo de 2GB (2 x 1G) durante el peak de ordenamiento. Si pusiéramos un valor muy alto aquí, multiplicaríamos el consumo y colapsaríamos la memoria del trabajo.
- `MEM_JAVA="6g"`: Configura el espacio de memoria máximo (conocido como Heap) que tendrá disponible Java para ejecutar la herramienta Picard. Picard corre después del mapeo (no al mismo tiempo), y al asignarle 6GB de los 12GB que pedimos dejamos un margen de seguridad para el sistema operativo sin exceder el límite del trabajo.

Esta configuración equilibrada es lo que permite que el script corra de forma fluida. Una regla de oro en bioinformática es siempre dejar un margen de RAM libre (en este caso unos 2GB) para las tareas básicas del sistema, lo que previene los errores de tipo *Out Of Memory*.

Sección de **mapeo y parámetros de BWA-MEM2**. Esta es la sección más importante del pipeline, aquí es donde transformamos las lecturas cortas de ADN (secuencias de letras A, C, T, G) en información posicional sobre un cromosoma. Para que el proceso sea eficiente, utilizamos una "tubería" (pipe) que conecta tres herramientas distintas sin necesidad de guardar archivos pesados entre medio.

```bash
RG="@RG\tID:${ID}\tSM:${ID}\tLB:${ID}\tPL:ILLUMINA\tPU:demo"
BAM_SORTED="${OUT_BAM}/${ID}.sorted.bam"
BAM_FINAL="${OUT_BAM}/${ID}.nodup.bam"

echo "[INFO] Iniciando mapeo para ${ID} (12G RAM)..."

set -x
bwa-mem2 mem -t "${THREADS}" -R "${RG}" "${REF}" "${R1}" "${R2}" \
  | samtools view -@ 1 -b -F 4 -q 20 - \
  | samtools sort -@ "${SORT_THREADS}" -m "${MEM_SORT}" -T "${TMP}/${ID}.sort" -O BAM -o "${BAM_SORTED}" -
set +x
```

El detalle de este proceso de mapeo y filtrado es el siguiente:
- `RG` (Read Group): Define la identidad de nuestras lecturas. El Read Group contiene información sobre la muestra (SM), la librería (LB) y la plataforma de secuenciación (PL). Muchas herramientas posteriores, como GATK, exigen que esta información esté incrustada en el archivo para poder procesar los datos correctamente.
- `bwa-mem2 mem`: Es el algoritmo de alineamiento. Toma las lecturas R1 y R2 y busca su posición más probable en el genoma de referencia (REF). Al usar la versión 2 de BWA, aprovechamos instrucciones avanzadas de los procesadores modernos para que el cálculo sea significativamente más rápido.
- El símbolo del pipe (`|`): Funciona como una cinta transportadora. En lugar de escribir un archivo gigante en el disco después de mapear, el pipe pasa los datos directamente en la memoria RAM a la siguiente herramienta. Esto ahorra mucho espacio y tiempo de escritura.
- `samtools view -F 4 -q 20`: Actúa como un filtro de calidad. El parámetro `-F 4` indica que solo queremos conservar los reads que se mapearon con éxito (descarta los "unmapped"). El parámetro `-q 20` descarta alineamientos ambiguos o de baja calidad (MAPQ menor a 20). Esto asegura que los datos que usaremos después sean confiables.
- `samtools sort`: Los alineadores entregan los resultados en el orden en que aparecen en el archivo FASTQ (desordenados respecto al genoma). Este comando organiza las lecturas según su posición en el cromosoma (coordenadas). Es un paso obligatorio porque casi todas las herramientas de visualización y análisis requieren que el archivo BAM esté ordenado.
- `set -x` y `set +x`: Estos comandos rodean el bloque principal. Lo que hacen es imprimir en el archivo de error (.err) el comando exacto que se está ejecutando. Es sumamente útil para la transparencia y para detectar errores específicos durante el taller.

Al finalizar esta etapa, habremos pasado de gigabytes de secuencias desordenadas a un único archivo binario (BAM) que contiene solo las lecturas de alta calidad perfectamente ubicadas en el cromosoma de *Drosophila suzukii* que estamos usando.

Sección **marcado de duplicados de PCR**. En esta fase del procesamiento, identificamos y marcamos las lecturas que son duplicados técnicos. Los duplicados suelen ocurrir durante la preparación de la librería genómica (específicamente en la amplificación por PCR) y pueden sesgar los resultados si se interpretan erróneamente como múltiples fragmentos de ADN independientes, cuando en realidad son copias de uno solo.

```bash
picard -Xmx${MEM_JAVA} -Djava.io.tmpdir="${TMP}" MarkDuplicates \
  I="${BAM_SORTED}" \
  O="${BAM_FINAL}" \
  M="${OUT_STATS}/${ID}.markdup.metrics.txt" \
  CREATE_INDEX=true \
  VALIDATION_STRINGENCY=SILENT
```

El detalle de este proceso de remoción de duplicados es el siguiente:
- `picard MarkDuplicates`: Es la herramienta utilizada para este propósito. Analiza las coordenadas de mapeo de cada par de lecturas para determinar si provienen del mismo fragmento original de ADN. Es un paso esencial para la limpieza de datos genómicos antes de buscar variantes (SNPs).
- `-Xmx${MEM_JAVA}`: Le indica a la máquina virtual de Java cuánta memoria RAM puede utilizar (6GB según nuestra configuración previa). Picard es una herramienta que consume mucha memoria, por lo que este límite evita que el proceso sea cancelado por el clúster al intentar sobrepasar los recursos asignados.
- `-Djava.io.tmpdir`: Define una ruta específica para archivos temporales. Picard escribe muchos datos intermedios en el disco; al dirigirlos a nuestra propia carpeta TMP, evitamos usar el directorio temporal por defecto del sistema, que suele ser pequeño y compartido por muchos usuarios en el clúster.
- `I` (Input) y `O` (Output): Establecen el archivo de entrada (el BAM que acabamos de ordenar) y el archivo de salida final. El resultado es un archivo BAM donde los duplicados han sido **marcados** (no eliminados) para que las herramientas posteriores de análisis los ignoren. Aunque el archivo se llama `nodup`, los duplicados siguen dentro del BAM, identificados con una marca (flag 1024).
- `M` (Metrics): Crea un informe de métricas en formato de texto. Este archivo nos dice qué porcentaje de la librería son duplicados. Es un indicador de calidad clave: un porcentaje muy alto de duplicación suele ser una señal de alerta sobre la calidad de la preparación de la muestra en el laboratorio.
- `CREATE_INDEX=true`: Ordena a Picard generar automáticamente el índice del archivo resultante (.bai). El índice funciona como el índice de un libro; permite que los programas accedan a cualquier parte del genoma sin tener que leer todo el archivo BAM desde el principio.
- `VALIDATION_STRINGENCY=SILENT`: Configura al programa para que sea menos estricto con errores menores de formato o advertencias en los encabezados. Esto asegura que el script sea más robusto y no se detenga por problemas técnicos irrelevantes que no afectan la calidad biológica del mapeo.

Sección **control de calidad y limpieza final**. Una vez que el archivo BAM está listo, es fundamental verificar la calidad del alineamiento antes de dar por terminado el proceso. Finalmente, realizamos una limpieza de los archivos intermedios para optimizar el espacio en disco.

```bash
# 5) Estadísticas rápidas (QC de mapeo)
samtools flagstat -@ "${THREADS}" "${BAM_FINAL}" > "${OUT_STATS}/${ID}.flagstat.txt"
samtools idxstats "${BAM_FINAL}" > "${OUT_STATS}/${ID}.idxstats.txt"

# 6) Limpieza
rm -f "${BAM_SORTED}"
rm -rf "${TMP}"

echo "[OK] Script ejecutado exitosamente para ${ID}."
```

El detalle de estos pasos finales es el siguiente:
- `samtools flagstat`: Genera un informe resumido con las estadísticas generales de alineamiento. Este comando nos permite ver rápidamente el porcentaje de lecturas que mapearon exitosamente y cuántas de ellas están "propiamente pareadas" (*properly paired*). Es el primer control de calidad para saber si nuestro experimento de secuenciación y el mapeo funcionaron correctamente.
- `samtools idxstats`: Proporciona un reporte detallado de cuántas lecturas se alinearon a cada secuencia de referencia (cromosoma o scaffold). En nuestro caso, como estamos trabajando con el cromosoma NC_092080.1 de *Drosophila suzukii*, este archivo nos confirmará cuántos datos logramos recuperar específicamente para esa región del genoma.
- `rm -f "${BAM_SORTED}"`: Elimina el archivo BAM ordenado inicial. Como ya generamos una versión final que tiene los duplicados marcados e indexados (BAM_FINAL), el archivo intermedio ya no es necesario. Borrarlo nos permite ahorrar varios GB de espacio.
- `rm -rf "${TMP}"`: Elimina la carpeta temporal de este trabajo. Durante el ordenamiento y el marcado de duplicados, los programas crean cientos de archivos pequeños. Si no los borramos, estos archivos pueden acumularse rápidamente.
- `echo "[OK] Script ejecutado exitosamente"`: Imprime un mensaje de confirmación en el archivo de salida estándar (.out). Si vemos este mensaje al final de nuestro log, tenemos la certeza de que el script completó todas sus etapas sin interrupciones.


---
### 1.3 Resultados del mapeo

El script de la sección anterior debería tardar unos **25 minutos** (en el clúster del NLHPC, con 4 CPUs). Podemos ver el avance que lleva en la carpeta `LOGS`.

```bash
cd /home/courses/${USER}/Day02/LOGS

ls
```

En ese directorio están dos documentos que son la salida estándar (terminación `.out`) y el registro de errores (terminación `.err`). El nombre de los documentos se refiere al nombre que le pusimos al trabajo en el encabezado del script, para este caso fue: `#SBATCH -J Ds_map`, seguido de un número que es el que fue asignado al trabajo por SLURM.

Si queremos ver el estado del análisis revisaremos el archivo `.err`. Si todo está bien, debería mostrar las instrucciones que indicamos en nuestro script.

```bash
+ bwa-mem2 mem -t 4 -R '@RG\tID:DSTEMU01\tSM:DSTEMU01\tLB:DSTEMU01\tPL:ILLUMINA\tPU:demo' [...]
+ samtools view -@ 1 -b -F 4 -q 20 -
+ samtools sort -@ 2 -m 1G -T /home/courses/studentXX/Day02/TMP/DSTEMU01/DSTEMU01.sort -O BAM -o [...]
Looking to launch executable "/home/courses/studentXX/.conda/envs/droso_map/bin/bwa-mem2.avx2", simd = .avx2
Launching executable "/home/courses/studentXX/.conda/envs/droso_map/bin/bwa-mem2.avx2"
[...]
```

Si aún no ha terminado, cancelaremos el trabajo usando el comando `scancel` y el número de trabajo asignado por SLURM. Recuerden que el número del trabajo es el que aparace en el nombre de los archivos `.err` y `.out`.

```bash
scancel XXXXX
```

Previamente corrimos BWA-MEM2 y ahora copiaremos los resultados a cada una de sus cuentas. Para que no hayan problemas primero **tienen que cancelar el trabajo** que estaban corriendo.

```bash
cp -r \
  /home/courses/student24/Day02_Backup/MAP \
  /home/courses/${USER}/Day02/
```

Ahora, en sus directorios `MAP` deberían tener dos carpetas `bam` y `stats`. En la primera, cada muestra debe tener dos archivos resultados del mapeo:

1. `DSTEMU01.nodup.bam` Es el archivo principal. Es un formato binario comprimido (BAM = *Binary Alignment Map*) que contiene todas las lecturas que mapearon contra el cromosoma de referencia. Al decir `nodup`, significa que ya pasó por Picard y los duplicados de PCR han sido marcados (o eliminados), lo que lo hace listo para el análisis de variantes (SNPs).

2. `DSTEMU01.nodup.bai` Es el **índice** del archivo BAM. Es análogo al índice de un libro. Los programas que leerán el archivo BAM no tendrán que abrir todo el archivo (que puede ser muy pesado), sino que consultan el .bai para saber exactamente en qué posición del archivo están las lecturas de una región específica. Sin el .bai, no se puede visualizar el BAM rápidamente.

Por otro lado, en la carpeta `stats` tenemos:

3. `DSTEMU01.flagstat.txt` Es un resumen estadístico rápido. Indica cuántos reads mapearon en total, cuántos pasaron los filtros de calidad y cuántos están correctamente pareados (*properly paired*). Es el primer lugar donde miramos para saber si el experimento funcionó: si el "% de mapeo" es muy bajo, algo salió mal en la secuenciación o en la preparación de la muestra.

4. `DSTEMU01.idxstats.txt` Este archivo es una tabla que desglosa el mapeo por cada secuencia de la referencia. En nuestro caso, como solo usamos un cromosoma, veremos una línea con el nombre de ese cromosoma, su longitud, cuántos reads mapearon ahí y cuántos reads no mapearon. Es ideal para confirmar que los datos se concentraron donde esperábamos.

5. `DSTEMU01.markdup.metrics.txt` Es el reporte generado por Picard. El dato más importante aquí es el *Percent Duplication*.

    - Si es bajo (ej. < 5-10%), la librería es de alta complejidad.

    - Si es muy alto (ej. > 30%), significa que perdiste mucha información en la PCR y estás leyendo muchas veces las mismas moléculas, lo cual no es ideal.


<details>
<summary><strong>Opcional: inspección del BAM</strong></summary>

Primero navegamos hacia el directorio donde están los archivos:

```bash
cd /home/courses/${USER}/Day02/MAP/bam
ls
```

Los archivos BAM son archivos binarios, por lo que no pueden leerse directamente con comandos como `cat`, `less` o `head`. Para inspeccionar su contenido necesitamos usar herramientas especializadas, en este caso **samtools**. Antes de usar samtools, es importante asegurarse de tener activado el ambiente conda correcto (`droso_map`), ya que ahí se encuentran instalados los programas que utilizaremos.

Entre los comando básicos, uno muy útil es contar cuántos reads contiene un BAM. Este comando convierte internamente el BAM (binario) a formato SAM y cuenta cuántas alineaciones contiene, sin imprimirlas en pantalla. Luego, entrega un único número que corresponde al total de reads almacenados en el BAM.

```bash
samtools view -c DSTEMU01.nodup.bam
```

En nuestro ejemplo, el resultado indica que el archivo DSTEMU01.nodup.bam contiene 2.281.357 reads, es decir, los reads que sobrevivieron al mapeo y a los filtros aplicados previamente.

También podemos ver el header del BAM:

```bash
samtools view -H DSTEMU01.nodup.bam
```

Este comando muestra únicamente el encabezado del archivo BAM, que contiene información descriptiva y técnica del alineamiento. Entre lo que se muestra, podemos identificar:
- Versión del formato BAM y tipo de ordenamiento (@HD)
- Secuencias de referencia usadas en el mapeo, por ejemplo cromosomas y sus longitudes (@SQ)
- Read groups, que indican a qué muestra pertenece cada read (@RG)
- Programas utilizados durante el pipeline, con versiones y comandos exactos (@PG)

El header permite reconstruir cómo se generó el BAM, lo que es clave para reproducibilidad y control de calidad.

<details>
<summary><strong>Ayuda visual: leyendo el header de <code>DSTEMU01.nodup.bam</code></strong></summary>

Este es el header que obtuvimos (acortamos las rutas y la línea de Picard, que es muy larga):

```text
@HD  VN:1.6  SO:coordinate
@SQ  SN:chrNC_092080.1  LN:26650000
@RG  ID:DSTEMU01  SM:DSTEMU01  LB:DSTEMU01  PL:ILLUMINA  PU:CL-Tem
@PG  ID:bwa-mem2      PN:bwa-mem2  VN:2.2.1   CL:bwa-mem2 mem -t 16 -R @RG\tID:DSTEMU01... REF/Dsuzukii.chrNC_092080.1.fa CLEAN/DSTEMU01_1.clean.fq.gz CLEAN/DSTEMU01_2.clean.fq.gz
@PG  ID:samtools      PN:samtools  PP:bwa-mem2    VN:1.22.1  CL:samtools view -@ 16 -b -F 4 -q 20 -
@PG  ID:samtools.1    PN:samtools  PP:samtools    VN:1.22.1  CL:samtools sort -@ 16 -m 1G ... -o MAP/bam/DSTEMU01.sorted.bam -
@PG  ID:MarkDuplicates             PP:samtools.1  VN:3.4.0   CL:MarkDuplicates INPUT=[...sorted.bam] OUTPUT=...nodup.bam ... REMOVE_DUPLICATES=false ...
@PG  ID:samtools.2    PN:samtools  PP:samtools.1  VN:1.25    CL:samtools view -H DSTEMU01.nodup.bam
```

| Línea | Campo | Valor | ¿Qué nos dice? |
|:--|:--|:--|:--|
| `@HD` | `VN` | `1.6` | Versión del formato SAM/BAM. |
| | `SO` | `coordinate` | Los reads están **ordenados por posición** en el genoma (lo hizo `samtools sort`). Es requisito para indexar el BAM y para llamar variantes. |
| `@SQ` | `SN`, `LN` | `chrNC_092080.1`, `26650000` | Las secuencias de la referencia y su largo. Coincide con nuestro `.fai`: una línea `@SQ` por cromosoma. |
| `@RG` | `ID`, `SM` | `DSTEMU01` | El **read group**: a qué muestra pertenecen los reads. Lo agregamos con `-R` en bwa-mem2. FreeBayes usa `SM` para separar las muestras cuando analizamos varios BAM juntos. |
| | `LB`, `PL`, `PU` | `DSTEMU01`, `ILLUMINA`, `CL-Tem` | Librería, plataforma y unidad (aquí, el código de la población, Temuco). |
| `@PG` | `ID`, `PP` | `bwa-mem2` → `samtools` → `samtools.1` → `MarkDuplicates` | La **historia** del archivo: cada programa que lo modificó, con su versión (`VN`) y el comando exacto (`CL`). `PP` indica el programa anterior, así que se puede seguir la cadena completa. |

Algunas cosas que podemos "leer" del header sin abrir el script:

- El mapeo se hizo con **bwa-mem2 2.2.1** y 16 hilos, a partir de las lecturas limpias de fastp.
- Se filtró con `samtools view -F 4 -q 20`: solo reads mapeados y con MAPQ ≥ 20.
- Picard MarkDuplicates corrió con `REMOVE_DUPLICATES=false`: a pesar del nombre `nodup`, los duplicados **no se eliminaron, se marcaron** (flag 1024). Los programas siguientes los ignoran al leer el BAM.
- La última línea `@PG` es el comando que acabamos de correr: samtools agrega su propio registro incluso al solo mirar el header.
- Este BAM se generó en otro clúster (las rutas originales eran de esa cuenta), lo que muestra por qué el header es tan útil: el archivo "recuerda" cómo se hizo, aunque se mueva de computador.

</details>

Ver los primeros reads del BAM:

```bash
samtools view DSTEMU01.nodup.bam | head
```

Este comando convierte el BAM a texto (formato SAM) y muestra las primeras líneas correspondientes a los primeros reads del archivo. Nos muestra:
- Identificador del read
- Flags que codifican información sobre el alineamiento
- Cromosoma y posición donde mapea
- Calidad de mapeo (MAPQ)
- CIGAR string, que describe cómo alinea el read
- Secuencia nucleotídica
- Calidades de base
- Tags adicionales generados durante el procesamiento (por ejemplo duplicados, mismatches, etc.)

Esto permite inspeccionar manualmente cómo luce un alineamiento real y verificar que el mapeo se haya realizado correctamente.

<details>
<summary><strong>Ayuda visual: leyendo un read del BAM</strong></summary>

Al final de la salida aparece `samtools view: writing to standard output failed: Broken pipe`. **No es un error real**: `head` cerró la conexión después de 10 líneas y samtools avisa que no pudo seguir escribiendo. Se puede ignorar.

Cada línea es un read, con 11 columnas obligatorias separadas por tabulaciones y luego *tags* opcionales. Tomemos este read (acortamos la secuencia y las calidades):

```text
A00133:8457:HG5W2DSX3:2:1325:9709:10826  163  chrNC_092080.1  3177  60  113M1D37M  =  3260  221  CCTTAACATAGC...  FFFFFFFFFF...  MC:Z:30M1D107M13S  MD:Z:113^G0C2T24G8  PG:Z:MarkDuplicates  RG:Z:DSTEMU01  NM:i:4  AS:i:128  XS:i:110
```

| # | Columna | Valor | Significado |
|:--|:--|:--|:--|
| 1 | QNAME | `A00133:8457:HG5W2DSX3:2:1325:9709:10826` | Nombre del read: instrumento (`A00133`, un NovaSeq), corrida, celda de flujo, carril (*lane*), *tile* y coordenadas x:y del cluster. R1 y R2 de un par tienen el mismo nombre. |
| 2 | FLAG | `163` | Suma de "banderas" que describen el read (ver abajo). |
| 3 | RNAME | `chrNC_092080.1` | Cromosoma donde mapeó. |
| 4 | POS | `3177` | Posición (base 1) donde empieza el alineamiento. |
| 5 | MAPQ | `60` | Calidad de mapeo: confianza en que esa es la posición correcta. 60 es el máximo de bwa-mem2. |
| 6 | CIGAR | `113M1D37M` | Cómo se alinea el read (ver abajo). |
| 7 | RNEXT | `=` | Cromosoma del otro read del par (`=` significa el mismo). |
| 8 | PNEXT | `3260` | Posición donde mapeó el otro read del par. |
| 9 | TLEN | `221` | Tamaño del inserto estimado a partir del mapeo (negativo para el read que está "a la derecha"). Comparen con lo que vimos en fastp. |
| 10 | SEQ | `CCTTAACATAGC...` | Secuencia del read (siempre en la hebra *forward* de la referencia). |
| 11 | QUAL | `FFFFFFFFFF...` | Calidad de cada base (Phred + 33). En estos datos solo aparecen unos pocos caracteres (`F` = Q37, `I` = Q40, `:` = Q25) porque el NovaSeq agrupa las calidades en categorías (*binning*). |

**FLAG.** Es una suma de potencias de 2; cada una es un "sí/no". Los cuatro valores que aparecen en nuestros reads son los típicos de pares bien mapeados:

| FLAG | Se descompone en | Significado |
|:--:|:--|:--|
| 99 | 1 + 2 + 32 + 64 | Pareado, par correcto, el compañero está en la hebra reversa, **es R1** |
| 147 | 1 + 2 + 16 + 128 | Pareado, par correcto, este read está en la hebra reversa, **es R2** |
| 83 | 1 + 2 + 16 + 64 | Pareado, par correcto, este read está en la hebra reversa, **es R1** |
| 163 | 1 + 2 + 32 + 128 | Pareado, par correcto, el compañero está en la hebra reversa, **es R2** |

Un read marcado como duplicado por Picard tendría además +1024. Para decodificar cualquier valor: `samtools flags 163` o la página [Explain SAM Flags](https://broadinstitute.github.io/picard/explain-flags.html).

**CIGAR.** Describe el alineamiento como pares número + letra:

```text
113M1D37M   →  113 bases alineadas | 1 base de la referencia ausente en el read (deleción) | 37 bases alineadas
91M2I57M    →  91 alineadas | 2 bases extra en el read (inserción) | 57 alineadas
135M15S     →  135 alineadas | 15 bases finales sin alinear (soft-clip: están en SEQ pero no se usan)
```

`M` = alineada (coincida o no con la referencia), `I` = inserción, `D` = deleción, `S` = *soft-clipping*.

**Tags.** Información adicional con formato `NOMBRE:TIPO:VALOR`:

| Tag | Ejemplo | Significado |
|:--|:--|:--|
| `NM` | `NM:i:4` | Número de diferencias con la referencia (mismatches + bases insertadas/deletadas). |
| `MD` | `MD:Z:113^G0C2T24G8` | Dónde están esas diferencias: 113 bases iguales, deleción de una `G` (`^G`), luego mismatches donde la referencia tiene `C`, `T` y `G`. Aquí pueden aparecer SNPs reales o errores. |
| `AS` | `AS:i:128` | Puntaje del mejor alineamiento. |
| `XS` | `XS:i:110` | Puntaje del **segundo mejor** sitio posible. |
| `MC` | `MC:Z:30M1D107M13S` | CIGAR del otro read del par. |
| `RG` | `RG:Z:DSTEMU01` | Read group (la muestra), igual que en el header. |
| `PG` | `PG:Z:MarkDuplicates` | Último programa que modificó el read. |

**Detalle interesante: MAPQ y regiones repetidas.** Los dos primeros reads del ejemplo tienen MAPQ 29 y 35, mientras que el resto tiene 60. Si miran sus secuencias, verán un motivo que se repite varias veces (`...CATAGCCCTAACAGTGGCCTTAA...`): es una región repetida al inicio del cromosoma. En esos reads, el segundo mejor sitio (`XS`) tiene un puntaje cercano al mejor (`AS`: 140 vs 126), así que bwa-mem2 no está tan seguro de dónde ubicarlos y baja el MAPQ. Cuando `AS` y `XS` están lejos (por ejemplo 140 vs 92), el MAPQ es 60. Este es el mismo tipo de problema que vimos con el satélite `CAGA` en FastQC, y por eso filtramos con `-q 20`.

</details>

</details>