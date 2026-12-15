# Calidad de los datos y trimeo

El objetivo de esta sesión es verificar la calidad de las secuencias y aprender algunos índices tradicionales para describir esta calidad. Para esto usaremos los programas `FastQC` y `MultiQC`. También realizaremos el trimeo de adaptadores y reads de mala calidad usando `fastp`. Con estos pasos dejaremos el set de datos preparado para realizar el mapeo de los reads y proceder con el llamado de variantes.

Antes de comenzar necesitamos copiar algunos de los datos que usaremos y el árbol de directorios desde la cuenta `student24`:

```bash
mkdir -p /home/courses/${USER}/Day02/{RAW,REF,scripts,CLEAN,LOGS,VARIANT,QC_pre/{fastqc,multiqc},QC_post/multiqc,MAP/{bam,stats}}
cp -r \
  /home/courses/student24/Day02/{RAW,REF,scripts,QC_pre} \
  /home/courses/${USER}/Day02/
```

**Nota:** en el clúster, su directorio personal (`~` o `$HOME`) es `/home/courses/studentXX`. Por eso `~/Day02` y `/home/courses/${USER}/Day02` son la misma carpeta; en el curso usaremos la segunda forma, que es más explícita.

 ---

## 1. Preparación

### 1.1 Solicitar recursos usando `srun`

En primer lugar, para poder correr un análisis en el servidor (o nodo), tenemos que solicitar recursos (CPUs y RAM) al clúster usando **SLURM** (Simple Linux Utility for Resource Management). SLURM es un software que funciona como un gestor de cargas de trabajo (*workload manager*) y planificador de trabajos (*__job__ scheduler*).

Sus funciones principales son:
- Asignación de recursos: Otorga a los usuarios acceso exclusivo a recursos informáticos (nodos) durante un tiempo determinado.
- Gestión de trabajos: Provee un framework para iniciar, ejecutar, monitorizar y gestionar las tareas (trabajos) en los nodos asignados.
- Planificación: Administra una cola de trabajos pendientes y decide cuándo y dónde se ejecutarán en el clúster.

En resumen, SLURM es el "cerebro" del clúster HPC que organiza y optimiza cómo se utilizan todos los servidores interconectados. La solicitud de recursos lo podemos hacer mediante un script de shell (`sbatch`) o, como lo haremos ahora, de forma "interactiva". Para esto, tenemos usar el comando `srun` y distintas opciones o argumentos (comúnmente llamados *flags*) con detalles de lo que solicitaremos a SLURM.

```bash
srun --partition=mi100 --reservation=mi100_genom --nodes=1 --cpus-per-task=4 --time=04:00:00 --mem=8G --pty bash
```

En la línea anterior, `srun` es el comando SLURM para ejecutar tareas en un trabajo (*job*) asignado (*allocated*). Además, mediante `--partition=mi100` y `--reservation=mi100_genom` usamos la partición y la reserva que el NLHPC creó para el curso; de la misma forma, usando `--nodes` indicamos en cuántos nodos correremos nuestro trabajo; `--cpus-per-task` indica el número de CPUs requeridas para cada tarea; `--time` es el límite de tiempo para el trabajo (*walltime*); `--mem` es la memoria real solicitada por nodo; `--pty` corre la tarea cero en pseudo-terminal, es decir, asigna una pseudo-terminal al trabajo con la que podremos interactuar. Por último, el comando `bash` (o `/bin/bash`) le indica a SLURM qué programa correr usando los recursos asignados, en este caso le indicamos a SLURM ejecutar el programa Bash (*Bourne Again SHell*). En nuestro ejemplo, hemos solicitado 1 nodo, 4 CPUs por tarea y 8 GB de memoria. Una vez asignados estos recursos, dispondremos de ellos por 4 horas.

Cabe mencionar que en el comando anterior hemos indicado nuestras opciones usando *long flags*. Esta convención es más comprensible porque consiste en palabras completas, aunque no es tan flexible o eficiente como usar *short flags*. A continuación se muestra la misma línea de comandos usando *short flags*:

```bash
# No es necesario correr este comando
# srun -p mi100 --reservation=mi100_genom -N 1 -c 4 -t 04:00:00 --mem=8G --pty bash
```

**Comentario:** el nodo reservado para el curso (`gn003`) tiene 128 CPUs que compartimos entre todas y todos. Por eso pedimos 4 CPUs por persona y, al terminar, salimos del nodo con `exit` para liberar los recursos.


### 1.2 Rutas y carpetas

Para simplificar y ayudarnos a no cometer errores en las rutas de las carpetas o archivos, las asignaremos a variables de entorno. Esto lo haremos definiendo una variable (e.g. `BASE`) a la cual se asignaremos un "valor" específico, en este caso el valor será la ruta `"/home/courses/$USER/Day02"`. Luego, podremos usar esa variable durante la sesión interactiva `srun` sin la necesidad de indicar la ruta cada vez. Esta asignación de variables de entorno se puede hacer con rutas (como nuestro caso), elementos, objetos, etc.

```bash
BASE="/home/courses/$USER/Day02"
RAW="${BASE}/RAW"
OUT_QC="${BASE}/QC_pre/fastqc"
OUT_MQC="${BASE}/QC_pre/multiqc"
```

Hemos definido 4 variables: `BASE` es la ruta *base* del Día 2 del curso; `RAW` es la ruta hacia los datos brutos (`*.fq.gz`), nótese que podemos usar la variable `BASE` para no tener que escribir toda la ruta hacia `RAW`; `OUT_QC` es la ruta de salida donde guardaremos los resultados de FastQC; y `OUT_MQC` es donde guardaremos los resultados de MultiQC. Las carpetas `BASE` y `RAW` ya existen, pero tenemos que crear las carpetas de salida para los resultados si es que no existen:

```bash
mkdir -p "${OUT_QC}" "${OUT_MQC}"
```

---

### 1.3 Creación del ambiente de trabajo

Antes de comenzar, debemos asegurarnos de contar con los programas que usaremos hoy: FastQC, MultiQC y fastp. En primer lugar podemos ver si existen módulos que los contengan usando:

```bash
module spider fastp
module spider FastQC
```

El clúster tiene módulos para ambos programas, pero **ninguno funciona en el nodo del curso** (`gn003`). Vale la pena ver por qué, porque son dos problemas muy comunes en HPC:

- **FastQC** (`FastQC/0.11.9-Java-11` y `FastQC/0.11.9-Java-1.8.0_232-b09-OpenJDK`): al ejecutarlo aparece `Can't locate FindBin.pm in @INC`. FastQC se lanza mediante un pequeño script en Perl, y a la instalación de Perl de este nodo le falta esa librería.
- **fastp** (`fastp/0.20.0-zen4-u`, que además requiere cargar antes `gcc/14.2.0-nlhpc`): al ejecutarlo aparece `Illegal instruction (core dumped)`. Esto ocurre cuando un programa fue compilado para procesadores con instrucciones que el nuestro no tiene (por ejemplo, otra generación de CPU). Además, es una versión de 2019.

En otras palabras: un mismo software puede funcionar en unos nodos y fallar en otros, según cómo y para qué procesador fue instalado. La solución es instalar los programas nosotros mismos en un ambiente (*environment*) usando **conda**. En el trabajo con HPC y análisis genómicos es fundamental manejar ambientes de software. Un ambiente es un espacio aislado donde se instalan programas y sus dependencias (librerías, versiones de Python, etc.) sin interferir con otros programas ni con el sistema base del clúster. Esto permite que distintos análisis utilicen herramientas y versiones diferentes de manera segura y reproducible. Para crear y gestionar estos ambientes utilizamos conda, que es un gestor de paquetes y de ambientes. Conda permite crear ambientes independientes, instalar software dentro de ellos y activarlos solo cuando se necesitan. De esta forma, cada etapa del pipeline (por ejemplo, control de calidad, trimeo o mapeo) puede usar su propio ambiente sin generar conflictos.

En este curso, conda se utiliza a través de Miniconda, que es una versión mínima de la plataforma Anaconda. Miniconda incluye únicamente lo esencial (conda y Python), lo que la hace más liviana y adecuada para entornos compartidos como un clúster. A partir de Miniconda, los ambientes se crean indicando un nombre y luego se activan cuando se quiere trabajar dentro de ellos. En la práctica, el flujo de trabajo consiste en: cargar Miniconda (mediante un módulo del clúster), crear un ambiente para una tarea específica, activar ese ambiente, instalar los programas necesarios y ejecutar el análisis. Al terminar, el ambiente puede desactivarse, dejando el sistema limpio para la siguiente etapa. El uso de ambientes es una buena práctica en genómica y en HPC, ya que facilita la reproducibilidad, reduce errores por incompatibilidades de software y permite que distintos usuarios trabajen de forma independiente dentro de un mismo clúster.

Instalaremos **FastQC, MultiQC y fastp juntos** en un mismo ambiente conda. En este caso, utilizaremos Miniconda provista como módulo por el cluster. Primero, cargamos el módulo de Miniconda:

```bash
# Partimos con una sesión limpia de módulos
module purge

# Ahora cargamos el módulo que nos interesa
module load miniconda3/24.7.1-zen4-5

# Habilitamos el comando "conda activate" en esta sesión
source "$(conda info --base)/etc/profile.d/conda.sh"
```

La última línea carga las funciones de conda en la sesión actual; sin ella, `conda activate` puede responder que primero hay que ejecutar `conda init`. **No usaremos `conda init`**: ese comando modifica de forma permanente su archivo `~/.bashrc` para cargar conda en cada inicio de sesión, lo que en un clúster con módulos suele generar conflictos. La línea `source …` hace lo mismo, pero solo para la sesión actual, y es exactamente la que usan los scripts `sbatch` del curso. Si cierran la sesión o se corta la conexión, deben repetir estas tres líneas.

Luego, creamos un nuevo ambiente llamado `fastp_trim`:

```bash
conda create -n fastp_trim -c conda-forge -c bioconda fastp fastqc multiqc
```

Aquí:
- `-n` le indica a conda el nombre del ambiente
- `fastp_trim` es un nombre descriptivo asociado al control de calidad y trimeo de lecturas
- `-c conda-forge -c bioconda` indica los repositorios (canales) desde donde se descargan los programas; el orden es importante para evitar conflictos
- `fastp fastqc multiqc` son los programas que se instalarán en el ambiente

La instalación puede tardar algunos minutos (todo el curso estará instalando al mismo tiempo). Mientras tanto, pueden leer qué evalúa cada gráfico de FastQC en la sección 2.1.

A continuación, activamos el ambiente recién creado:

```bash
conda activate fastp_trim
```

Podemos verificar que los tres programas quedaron correctamente instalados revisando sus versiones:

```bash
fastqc --version
multiqc --version
fastp -v
```

<details>
<summary><strong>Si no pudieron crear o activar el ambiente</strong></summary>

Si la instalación falla o tarda demasiado, pueden usar el ambiente que ya está instalado en la cuenta `student24`. Se activa indicando su ruta completa en lugar del nombre:

```bash
conda activate /home/courses/student24/.conda/envs/fastp_trim
```

Este ambiente es de solo lectura: pueden usar los programas, pero no instalar nada nuevo en él.

</details>

---

## 2. Control de calidad: FastQC y MultiQC

### 2.1 FastQC

Con el ambiente `fastp_trim` activo, ya podemos correr FastQC sobre todas las muestras. Usamos las *flags*: (i) que se procesen 4 archivos en paralelo (*threads*, `-t`), y (ii) que los archivos de salida se guarden en la carpeta `OUT_QC` (*output directory*, `-o`). El comando se aplica a todos los archivos de la carpeta `RAW` con extensión `*.fq.gz`.

```bash
cd "${RAW}"
fastqc -t 4 --outdir "${OUT_QC}" *.fq.gz

# Revisemos qué se generó: un .html y un .zip por cada archivo FASTQ
ls -lh "${OUT_QC}"
```

Para ver los resultados debemos descargar la carpeta `fastqc` (`/home/courses/$USER/Day02/QC_pre/fastqc`) desde Visual Studio Code a nuestro computador. Luego, podemos abrir los archivos `html` usando nuestro explorador preferido.

FastQC ([Andrews, 2010](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)) es una herramienta de control de calidad que evalúa distintos aspectos de las lecturas de secuenciación (FASTQ) antes de los análisis posteriores. Sus resultados se presentan como una serie de gráficos y estadísticas, cada uno acompañado de un estado (pass, warning o fail).

Los principales módulos que entrega FastQC son:
- **Basic Statistics:** resumen general del archivo, incluyendo número de lecturas, longitud de las secuencias y contenido global de GC. Sirve como chequeo inicial para verificar que los datos coincidan con lo esperado.
- **Per Base Sequence Quality:** muestra la distribución de la calidad (Phred) en cada posición de la lectura. Es uno de los gráficos más importantes, ya que permite detectar caídas de calidad hacia los extremos de las reads.
- **Per Sequence Quality Scores:** evalúa la calidad promedio por lectura completa, útil para identificar si existe un subconjunto de lecturas de muy baja calidad.
- **Per Base Sequence Content:** indica la proporción de cada nucleótido (A, T, C, G) en cada posición. Desbalances fuertes pueden sugerir sesgos técnicos, especialmente al inicio de las lecturas.
- **Per Sequence GC Content:** compara la distribución de GC observada con una esperada. Desviaciones importantes pueden indicar contaminación o mezcla de orígenes genómicos.
- **Sequence Length Distribution:** muestra la longitud de las lecturas. Es especialmente relevante si se han aplicado pasos de trimming o filtrado.
- **Sequence Duplication Levels:** estima el nivel de duplicación de lecturas, lo que puede reflejar baja complejidad de librería o sobre-amplificación por PCR.
- **Overrepresented Sequences:** identifica secuencias que aparecen con frecuencia inusualmente alta, comúnmente asociadas a adaptadores, primers o contaminantes.
- **Adapter Content:** detecta la presencia de adaptadores a lo largo de las lecturas, indicando si es necesario realizar trimming antes del mapeo.

En conjunto, FastQC permite evaluar rápidamente la calidad global de los datos, detectar problemas técnicos comunes y decidir si es necesario aplicar pasos adicionales de limpieza antes de continuar con los análisis genómicos.

<details>
<summary><strong>Si FastQC no corrió o no terminó</strong></summary>

En la carpeta `QC_pre/fastqc` que copiamos al inicio desde `student24` ya vienen los reportes de FastQC calculados previamente. Si su FastQC falló, pueden continuar con esos resultados: MultiQC (sección 2.2) los leerá igual.

</details>

#### Interpretando nuestros resultados

FastQC asigna a cada módulo un estado **PASS**, **WARN** o **FAIL** usando umbrales pensados para una librería "típica". Un FAIL **no significa** que la muestra sea mala: significa que hay que mirar ese gráfico y entender por qué. Este es el resumen de nuestras 4 muestras:

| Muestra | Pares de lecturas | Largo | Per sequence GC content | Overrepresented sequences | Adapter Content | Per tile quality |
|:--|:--:|:--:|:--:|:--:|:--:|:--:|
| DSTEMU01 (Chile) | ~3,8 M | 150 pb | FAIL | FAIL / WARN | **FAIL** | PASS |
| SRR10260014 (Francia) | ~3,4 M | 125 pb | FAIL | WARN | PASS | WARN |
| SRR10260016 (China) | ~3,2 M | 125 pb | FAIL | WARN | PASS | WARN |
| SRR10260022 (Japón) | ~3,2 M | 125 pb | FAIL | WARN | PASS | WARN |

Son lecturas submuestreadas (unos 3 millones de pares por muestra) para que los análisis del curso sean rápidos. Revisemos los puntos que llaman la atención:

**1. Overrepresented sequences: un repetido del genoma, no una contaminación.** Abran esta sección en el reporte de `DSTEMU01_1`. Las secuencias más frecuentes son todas variantes de lo mismo:

```text
CAGACAGACAGACAGACAGACAGACAGACAGACAGACAGACAGACAGACA   1,0 %   No Hit
TGTCTGTCTGTCTGTCTGTCTGTCTGTCTGTCTGTCTGTCTGTCTGTCTG   0,75 %  No Hit
GACAGACAGACAGACAGACAGACAGACAGACAGACAGACAGACAGACAGA   0,72 %  No Hit
```

Es el motivo `CAGA` repetido en tándem (y `TCTG`, que es la misma secuencia leída en la otra hebra). Es un **satélite**, un tipo de ADN repetitivo abundante en las regiones heterocromáticas del genoma; recuerden que el genoma de *D. suzukii* tiene más de la mitad de su secuencia compuesta por elementos repetidos. La columna *Possible Source* dice `No Hit`: no coincide con adaptadores ni contaminantes conocidos. Y aparece en **las cuatro muestras**, de poblaciones de distintos continentes y secuenciadas en dos plataformas distintas, lo que confirma que es una característica biológica de la especie y no un problema técnico.

**2. Per sequence GC content: explicado por ese mismo satélite.** El GC medio de las lecturas es 40 %, igual al del genoma de referencia (~40,5 %), pero la distribución tiene **dos picos**: uno cerca de 38 % (el genoma "normal") y otro, muy angosto, en **50 %**. ¿De dónde sale ese 50 %? `CAGA` tiene 2 bases G/C de 4: cualquier lectura compuesta solo por ese satélite tiene exactamente 50 % de GC. FastQC espera una distribución normal con un solo pico, por eso marca FAIL. Una contaminación (por ejemplo, bacterias) también produciría un segundo pico, pero en ese caso veríamos secuencias sobrerrepresentadas con *hits* conocidos o un pico ancho; aquí todo apunta al repetido.

**3. Adapter Content: solo en nuestra muestra, y por una razón técnica.** En `DSTEMU01` el adaptador Illumina Universal aumenta hacia el final de la lectura hasta ~10 % de las lecturas en la posición 130; en las muestras de NCBI no supera 0,4 %. Cuando el fragmento de ADN es más corto que el largo de lectura (aquí 150 pb), el secuenciador sigue leyendo y entra en el adaptador. Con lecturas de 125 pb esto pasa menos. Esto es exactamente lo que corregirá fastp con `--detect_adapter_for_pe`.

**4. Calidad por posición y por *tile*: dos plataformas distintas.** Comparen el gráfico *Per base sequence quality* de `DSTEMU01` y de `SRR10260014`:
- `DSTEMU01` tiene calidades muy altas y casi constantes (mediana Q37 en todas las posiciones), con pocos valores posibles. Esto es típico de los secuenciadores Illumina recientes, que agrupan las calidades en unas pocas categorías (*binning*).
- Las muestras `SRR` (Illumina HiSeq 2500) tienen calidades algo más bajas y más variables, y su calidad cae en el extremo de la lectura (el 10 % peor de las bases llega a ~Q15 en la última posición). El WARN en *Per tile sequence quality* indica que algunas zonas de la celda de flujo (*tiles*) leyeron peor que otras, algo común en esa plataforma.

**Lección:** combinar datos propios con datos públicos implica combinar **plataformas, largos de lectura y años distintos**. Por eso es tan importante aplicar a todas las muestras el **mismo** control de calidad y la misma limpieza antes de compararlas.

<details>
<summary><strong>Preguntas para discutir</strong></summary>

1. Si el satélite `CAGA` es parte real del genoma, ¿debería eliminarse con fastp? ¿Qué pasará con esas lecturas al mapearlas?
2. ¿Por qué `DSTEMU01` tiene más adaptadores que las muestras de NCBI, si todas son Illumina?
3. Busquen el módulo *Sequence Duplication Levels*: ¿qué porcentaje de lecturas quedaría tras eliminar duplicados? ¿Es preocupante?

*Respuestas de referencia:* (1) No: no es un artefacto. fastp no lo elimina; al mapear, muchas de esas lecturas tendrán baja calidad de mapeo (MAPQ) porque el motivo se repite en muchas partes del genoma, y se filtrarán más adelante. (2) Depende del largo de lectura (150 vs 125 pb) y del tamaño de los fragmentos de la librería, no de la marca del secuenciador. (3) Entre 87 % y 93 %: una duplicación baja y esperable para genoma completo.

</details>

---

### 2.2 MultiQC

MultiQC también quedó instalado en el ambiente `fastp_trim`, así que no necesitamos cargar nada más.

**Comentario:** en el clúster también existe un módulo de MultiQC (`MultiQC/1.14`, que requiere cargar antes `intel-compilers/2022.0.1` e `impi/2021.5.0`). No lo usaremos aquí porque mezclar módulos y ambientes conda en una misma sesión puede generar conflictos entre versiones de Python; en general, conviene elegir **una** de las dos formas para cada paso.

Antes de correr MultiQC, volveremos a la carpeta base, así podremos indicar correctamente las rutas de entrada y salida. Luego, para correr MultiQC usaremos el comando `multiqc` usando una *flag* que indica que el reporte de salida con los resultados se guarde en la carpeta `OUT_MQC` (*output directory*, `-o`). Este comando, se correrá usando todos los reportes de FastQC que se encuentran en la carpeta `OUT_QC`.

```bash
cd "${BASE}"
multiqc -o "${OUT_MQC}" "${OUT_QC}"
```

Recuerden que para ver los resultados debemos descargar la carpeta `multiqc` desde Visual Studio Code a nuestro computador. Luego, podemos abrir los archivos `html` usando nuestro explorador preferido.

MultiQC ([Ewels et al., 2016](https://doi.org/10.1093/bioinformatics/btw354)) es una herramienta que integra y resume los resultados de control de calidad generados por múltiples programas (como FastQC y fastp) y por múltiples muestras, en un único reporte HTML. Su objetivo principal es facilitar la comparación entre muestras y obtener una visión global del dataset.

En el contexto del curso, MultiQC se utiliza principalmente para agrupar y sintetizar los resultados de FastQC, evitando revisar archivos individuales uno por uno.

Los principales elementos que entrega MultiQC son:
- **General Statistics:** una tabla resumen donde cada fila corresponde a una muestra y cada columna a una métrica clave (por ejemplo, número de lecturas, calidad media, porcentaje de GC, niveles de duplicación). Esta tabla permite comparar rápidamente la calidad entre muestras e identificar outliers.
- **Resumen de estados (pass/warning/fail):** MultiQC consolida los estados de FastQC para cada módulo, lo que ayuda a detectar patrones sistemáticos de advertencias o fallas en varias muestras.
- **Gráficos agregados de calidad:** combina los gráficos de FastQC (por ejemplo, calidad por base o contenido GC) mostrando distribuciones globales o superpuestas, lo que permite evaluar la consistencia de la calidad a lo largo de todo el conjunto de datos.
- **Distribución de longitudes de lectura:** muestra de forma comparativa si todas las muestras tienen longitudes similares o si algunas fueron más afectadas por trimming o filtrado.
- **Duplicación y complejidad:** resume los niveles de duplicación entre muestras, útil para detectar librerías con baja complejidad o problemas de amplificación.
- **Contenido de adaptadores y secuencias sobre-representadas:** permite evaluar si el trimming fue necesario o efectivo, y si aún persisten señales de adaptadores o contaminantes.

En conjunto, MultiQC transforma múltiples reportes individuales en una visión integrada del control de calidad, facilitando la toma de decisiones sobre limpieza de datos y asegurando consistencia antes de avanzar a etapas como mapeo o llamado de variantes.


---

## 3. Trimming con fastp

El trimming (o trimeo) es el proceso mediante el cual se recortan o eliminan partes no deseadas de las lecturas de secuenciación antes de realizar análisis posteriores, como el mapeo o el llamado de variantes. Su objetivo principal es mejorar la calidad de los datos, reduciendo el impacto de errores técnicos propios del proceso de secuenciación.

Durante la secuenciación, es común que:
- la calidad de las bases disminuya hacia los extremos de las lecturas
- queden restos de adaptadores o primers
- existan bases de muy baja calidad que introducen ruido en los análisis

Si estas regiones no se eliminan, pueden provocar:
- mapeos incorrectos o ambiguos
- disminución de la eficiencia de alineamiento
- falsos positivos en análisis posteriores

Por estas razones, el trimming es un paso estándar en la mayoría de los pipelines genómicos. Existen varios programas para realizar trimming de lecturas, entre ellos Trimmomatic, Cutadapt, Trim Galore y fastp, cada uno con enfoques y características particulares. En este curso utilizaremos **fastp** ([Chen et al., 2018](https://doi.org/10.1093/bioinformatics/bty560)), una herramienta moderna y eficiente que integra en un solo paso el trimming por calidad, la detección y eliminación de adaptadores, y la generación de reportes de control de calidad, lo que la hace especialmente adecuada para flujos de trabajo en HPC y para fines docentes.

---
### 3.1 Trimming con fastp

El ambiente `fastp_trim` sigue activo desde la sección 1.3, así que podemos correr fastp directamente. Primero definimos los directorios donde se guardarán los resultados del trimming y los reportes generados por fastp. Estos directorios se crearán solo si no existen.

```bash
CLEAN="/home/courses/$USER/Day02/CLEAN"
REP="/home/courses/$USER/Day02/fastp_reports"

mkdir -p "${CLEAN}" "${REP}"
```

Luego, nos movemos al directorio donde se encuentran los datos brutos de secuenciación.
```bash
cd "${RAW}"
```

**Importante:** seguimos trabajando en el nodo de cómputo que pedimos al inicio con `srun`. Si en algún momento salieron del nodo (o se cortó la conexión), vuelvan a pedir recursos con el `srun` de la sección 1.1, vuelvan a definir las variables (`RAW`, `CLEAN`, `REP`) y vuelvan a activar el ambiente (las tres líneas de la sección 1.3 y `conda activate fastp_trim`): las variables y el ambiente se pierden al abrir una sesión nueva. Pueden revisar en qué nodo están con `hostname` (debería decir `gn003`).

El comando para ejecutar fastp en **una** muestra (DSTEMU01) es:

```bash
fastp \
    --in1 "${RAW}/DSTEMU01_1.fq.gz" --in2 "${RAW}/DSTEMU01_2.fq.gz" \
    --out1 "${CLEAN}/DSTEMU01_1.clean.fq.gz" \
    --out2 "${CLEAN}/DSTEMU01_2.clean.fq.gz" \
    --detect_adapter_for_pe \
    --trim_poly_g \
    --cut_front --cut_tail --cut_mean_quality 20 \
    --length_required 50 \
    --thread 4 \
    --html "${REP}/DSTEMU01.fastp.html" \
    --json "${REP}/DSTEMU01.fastp.json"
```

A continuación se explica qué hace cada parte del comando.

| Categoría | Argumento | Qué hace |
|---------|-----------|----------|
| Entradas | `--in1`, `--in2` | Define los archivos de entrada correspondientes a las lecturas pareadas (R1 y R2). |
| Salidas | `--out1`, `--out2` | Define los archivos de salida para las lecturas trimeadas, manteniendo el nombre de la muestra y añadiendo el sufijo `.clean`. |
| Adaptadores | `--detect_adapter_for_pe` | Detecta y elimina adaptadores automáticamente en datos paired-end. |
| Sesgo Illumina | `--trim_poly_g` | Elimina colas de bases G consecutivas, comunes en secuenciación Illumina de dos colores. |
| Calidad | `--cut_front` | Recorta bases de baja calidad desde el inicio de la lectura. |
| Calidad | `--cut_tail` | Recorta bases de baja calidad desde el final de la lectura. |
| Calidad | `--cut_mean_quality 20` | Define un umbral de calidad promedio (Phred 20) para el trimming. |
| Longitud | `--length_required 50` | Descarta lecturas que quedan con menos de 50 bases tras el trimming. |
| Rendimiento | `--thread 4` | Indica el número de hilos de CPU usados por fastp (igual a las CPUs pedidas con `srun`). |
| Reportes | `--html` | Genera un reporte HTML interactivo con estadísticas antes y después del trimming. |
| Reportes | `--json` | Genera un archivo JSON con estadísticas, útil para integración con MultiQC. |


Una vez finalizado el proceso, los archivos trimeados quedarán listos para los siguientes pasos del pipeline. Los reportes HTML de fastp permiten además evaluar rápidamente el efecto del trimming sobre la calidad de las lecturas. El reporte HTML de fastp entrega un resumen visual y estadístico del proceso de trimming, permitiendo evaluar cómo eran los datos antes del filtrado y cómo quedaron después.

El reporte está organizado en secciones que describen distintos aspectos de la calidad de los datos. Después del **Summary**, el reporte HTML de fastp presenta una serie de secciones que describen distintos aspectos de la calidad de los datos y del efecto del trimming.

- **Adapters:** en esta sección se reporta la detección de adaptadores. Fastp evalúa de forma separada read1 y read2, mostrando cuántas lecturas contienen secuencias compatibles con adaptadores. Esta información permite confirmar si la presencia de adaptadores era relevante en los datos originales y si su eliminación fue necesaria.

- **Insert size estimation:** esta sección corresponde a una estimación del tamaño del inserto basada en el análisis de solapamiento entre lecturas paired-end. Fastp identifica pares de lecturas que se sobreponen y, a partir de ello, infiere la distancia entre ambos extremos del fragmento original. El reporte indica el porcentaje de lecturas que no pudieron ser solapadas, lo que puede deberse a insertos muy cortos, muy largos o a un alto nivel de errores de secuenciación. Este resultado permite evaluar si el tamaño de inserto concuerda con lo esperado para la librería.

- **Filtering statistics:** en esta sección se muestran gráficos de calidad por posición antes y después del trimming, tanto para read1 como para read2. En estos gráficos, el eje X representa la posición dentro de la lectura y el eje Y representa la calidad promedio de las bases. La comparación entre el estado previo y posterior al filtrado permite visualizar directamente la mejora en la calidad, especialmente en los extremos de las lecturas.

- **Quality score histogram:** estos histogramas muestran la distribución global de la calidad de las bases antes y después del trimming. El eje X corresponde al puntaje de calidad (Phred) y el eje Y al número de bases con ese puntaje. Esta sección permite evaluar si el filtrado produjo un desplazamiento de la distribución hacia valores de mayor calidad.

- **Base counts:** en estos gráficos se muestra la composición de bases a lo largo de la lectura, separados por read1 y read2, y comparando el estado antes y después del trimming. El eje X representa la posición en la lectura y el eje Y muestra la proporción relativa de cada nucleótido (A, T, C y G). Esta sección permite detectar sesgos en la composición de bases y evaluar si el trimming contribuyó a reducirlos.

- **KMER counting:** esta sección presenta la frecuencia de pequeños motivos de secuencia (k-mers) en las lecturas, nuevamente separadas por read y por estado antes y después del trimming. La sobre-representación de ciertos k-mers puede indicar adaptadores residuales, contaminación o artefactos técnicos. Comparar estas secciones antes y después del trimming permite verificar si estos patrones fueron efectivamente eliminados o reducidos.

En conjunto, estas secciones permiten evaluar de manera detallada y comparativa el impacto del trimming sobre la calidad de los datos, facilitando la validación de los parámetros utilizados y asegurando que las lecturas estén listas para las etapas posteriores del análisis genómico.

#### Leyendo el reporte de `DSTEMU01`

Abran `DSTEMU01.fastp.html` y busquen los siguientes puntos. Los valores son los que obtuvimos al preparar el curso con fastp 1.4.0.

**Summary → General.** fastp detectó por sí solo los adaptadores, sin que se los indicáramos:

```text
Detected read1 adapter: AGATCGGAAGAGCACACGTCTGAACTCCAGTCA -> Illumina TruSeq Adapter Read 1
Detected read2 adapter: AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT -> Illumina TruSeq Adapter Read 2
```

Los dos comienzan con `AGATCGGAAGAGC`, que es la secuencia que FastQC busca como *Illumina Universal Adapter*: es el mismo adaptador que vimos aumentar hacia el final de las lecturas en el reporte de FastQC. En la sección **Adapters** verán cuántas lecturas tenían cada fragmento del adaptador: algunas tienen solo `A` o `AG` (el adaptador recién empezaba al final de la lectura) y otras la secuencia completa (el fragmento de ADN era mucho más corto que la lectura).

**Before / After filtering.**

| | Antes | Después |
|:--|:--:|:--:|
| Lecturas | 7,58 M | 7,54 M (99,5 % pasa los filtros) |
| Bases | 1,137 G | 1,094 G |
| Q30 | 98,6 % | 98,6 % |
| GC | 40,4 % | 40,1 % |
| Largo medio | 150 pb | 144 pb |

Las lecturas casi no se pierden (0,5 %), pero sí se pierde ~4 % de las **bases**: fastp prefirió **recortar** los extremos con adaptador antes que **descartar** lecturas completas. Ese es el comportamiento que queremos.

**Filtering result.** Indica por qué se descartaron las lecturas que no pasaron:

- `reads with low quality: 0`: ninguna lectura se descartó por mala calidad, porque la calidad ya era muy alta y `--cut_front`/`--cut_tail` recortaron las pocas bases malas de los extremos.
- `reads with too many N: 16 408` (0,2 %): lecturas con demasiadas bases indeterminadas (`N`).
- `reads too short: 20 034` (0,3 %): lecturas que quedaron con menos de 50 pb después del recorte (`--length_required 50`), casi siempre porque eran mayoritariamente adaptador.

**Insert size estimation.** El **inserto** es el fragmento de ADN de la mosca que quedó entre los dos adaptadores. fastp lo estima buscando pares de lecturas cuyos extremos se solapan:

```text
             inserto (ADN de la mosca)
         |===============================|
R1  ---------------------->
                         <---------------------- R2
```

- Si el inserto mide **más de 150 pb** (el largo de lectura), R1 y R2 nunca llegan al adaptador.
- Si mide **menos de 150 pb**, cada lectura atraviesa el inserto completo y sigue leyendo el adaptador. **Esas son las lecturas que fastp recortó.**

En `DSTEMU01`, el 31,8 % de los pares no se solapa (insertos de más de ~270 pb) y, entre los que sí se solapan, cerca del 14 % de los pares tiene insertos menores a 150 pb. Esto calza con el ~15 % de lecturas con adaptador recortado y con el FAIL de *Adapter Content* en FastQC. **Ojo:** el valor `Insert size peak: 150` no es el tamaño típico de la librería: fastp solo puede medir insertos que se solapan, y la mayoría son más largos que lo que puede detectar.

**Quality.** La calidad media por posición es ~Q37 de principio a fin, tanto antes como después. En estos datos el trimeo no "mejora" la calidad porque ya era excelente; su efecto principal fue eliminar adaptadores. En las muestras `SRR` (HiSeq 2500), en cambio, sí verán que la curva *After filtering* es más alta en los extremos que la curva *Before filtering*.

<details>
<summary><strong>¿Por qué FastQC y fastp reportan niveles de duplicación tan distintos?</strong></summary>

FastQC indicaba que, tras eliminar duplicados, quedaría ~87 % de las lecturas (es decir, ~13 % de duplicación), mientras que fastp reporta un `duplication rate` de 3,7 %. No es una contradicción: **miden cosas distintas**.

- **FastQC** analiza cada archivo (R1 o R2) por separado y compara secuencias individuales. Dos lecturas iguales en R1 pueden venir de fragmentos distintos que simplemente comienzan en el mismo lugar, o de un satélite repetido como `CAGA`.
- **fastp** considera el **par** (R1 + R2): para que dos pares sean duplicados, ambos extremos deben coincidir. Esto se acerca mucho más a lo que es un duplicado de PCR real.

La duplicación que realmente nos importa la mediremos después del mapeo, al marcar duplicados con Picard (Day02_02), porque ahí se usa la posición en el genoma de ambos extremos.

</details>


---
### 3.2 Loop usando fastp

En la sección anterior corrimos fastp sobre una muestra. En un caso real, lo más práctico sería correr el análisis para todas las muestras que tenga en el directorio. Esto se puede hacer mediante un **loop**

```bash
# Loop sobre R1
for R1 in "${RAW}"/*_1.fq.gz; do
    # Inferir R2
    R2="${R1/_1.fq.gz/_2.fq.gz}"

    # Nombre base (sin _1.fq.gz)
    base=$(basename "${R1}" _1.fq.gz)

    echo "Procesando: ${base}"

    fastp \
        --in1 "${R1}" --in2 "${R2}" \
        --out1 "${CLEAN}/${base}_1.clean.fq.gz" \
        --out2 "${CLEAN}/${base}_2.clean.fq.gz" \
        --detect_adapter_for_pe \
        --trim_poly_g \
        --cut_front --cut_tail --cut_mean_quality 20 \
        --length_required 50 \
        --thread 4 \
        --html "${REP}/${base}.fastp.html" \
        --json "${REP}/${base}.fastp.json"

done
```

<details>
<summary><strong>Si el trimeo no alcanzó a terminar</strong></summary>

Para continuar con el mapeo necesitamos las lecturas limpias de todas las muestras. Si el loop no alcanzó a terminar, deténganlo con `Ctrl + C` y copien los resultados que ya preparamos:

```bash
cp -r /home/courses/student24/Day02_Backup/CLEAN/* /home/courses/${USER}/Day02/CLEAN/
cp -r /home/courses/student24/Day02_Backup/fastp_reports /home/courses/${USER}/Day02/
```

</details>

---
### 3.3 ¿Qué hizo fastp?

Para comparar antes y después del trimeo no necesitamos volver a correr FastQC: fastp ya calculó estadísticas de ambos momentos en sus reportes (`.html` y `.json`). Podemos resumirlas todas juntas con MultiQC, que reconoce los archivos `.json` de fastp. Primero creamos la carpeta de salida (MultiQC no crea carpetas intermedias, y si `QC_post` no existe termina con un error `FileNotFoundError`):

```bash
cd "${BASE}"
OUT_MQC_POST="${BASE}/QC_post/multiqc"
mkdir -p "${OUT_MQC_POST}"

multiqc -o "${OUT_MQC_POST}" "${REP}"
```

Descarguen la carpeta `QC_post/multiqc` con VS Code y abran `multiqc_report.html`. En la tabla **General Statistics** deberían ver valores como estos (son los que obtuvimos al preparar el curso):

| Muestra | % Duplication | Reads After Filtering | GC content | % PF (Reads) | % Adapter |
|:--|:--:|:--:|:--:|:--:|:--:|
| DSTEMU01 | 3,7 % | 7,54 M | 40,1 % | 99,5 % | 15,1 % |
| SRR10260014 | 2,4 % | 6,62 M | 40,0 % | 98,7 % | 2,9 % |
| SRR10260016 | 2,1 % | 6,26 M | 40,1 % | 98,8 % | 3,0 % |
| SRR10260022 | 1,4 % | 6,00 M | 40,0 % | 95,1 % | 4,3 % |

**Ojo con las unidades: lecturas vs pares.** MultiQC y fastp cuentan **lecturas individuales**, sumando R1 y R2. FastQC, en cambio, analiza cada archivo por separado, así que su *Total Sequences* corresponde a **pares**. Por eso `DSTEMU01` aparece con ~3,8 M en FastQC (sección 2.1) y con ~7,5 M en MultiQC: es el mismo dato, contado de dos formas (7,58 M lecturas = 3,79 M pares × 2). Al comparar reportes de distintos programas, revisen siempre qué está contando cada uno.

Otras columnas están ocultas por defecto (`% > Q30`, `Mb Q30 bases`, `% PF (Bases)` y el largo medio de R1 y R2); se pueden mostrar con el botón **Configure Columns** sobre la tabla. Para ver el antes y el después, estos son los valores de los reportes `.json` de fastp:

| Muestra | Lecturas antes → después | Bases que pasan el filtro | Largo medio después | Q30 antes → después |
|:--|:--:|:--:|:--:|:--:|
| DSTEMU01 | 7,58 M → 7,54 M | 96,2 % | 144 pb | 98,6 % → 98,6 % |
| SRR10260014 | 6,71 M → 6,62 M | 97,5 % | 123 pb | 86,3 % → 87,3 % |
| SRR10260016 | 6,34 M → 6,26 M | 97,6 % | 123 pb | 84,7 % → 85,7 % |
| SRR10260022 | 6,31 M → 6,00 M | 94,2 % | 123 pb | 87,3 % → 88,5 % |

*Q30: porcentaje de bases con calidad ≥ 30 (1 error en 1.000). % Adapter: porcentaje de lecturas a las que se les recortó adaptador.*

Noten cómo cada muestra respondió a su problema principal:
- En `DSTEMU01` el cambio importante fue el **recorte de adaptadores** (15 % de las lecturas), que acortó el largo medio de 150 a 144 pb. Casi no se pierden lecturas (99,5 % pasa), pero sí ~4 % de las bases. Su calidad ya era muy alta, por eso el Q30 no cambia.
- En las muestras `SRR` el efecto principal fue el **recorte por calidad**: el Q30 sube alrededor de un punto y se descartan las lecturas que quedaron con menos de 50 pb (`--length_required 50`). `SRR10260022` es la que más lecturas pierde (~5 %).
- En todas, más del 95 % de las lecturas sobrevive a la limpieza: los datos eran buenos y el trimeo solo quitó lo necesario.
- La duplicación que reporta fastp es baja en todas (1–4 %); recuerden que se calcula por **pares** y no por archivo como en FastQC.
