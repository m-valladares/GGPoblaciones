 # Variant Calling

Una vez que contamos con archivos BAM limpios, ordenados e indexados, el siguiente paso del pipeline es el llamado de variantes (*Variant Calling*).
Este proceso consiste en identificar posiciones del genoma donde las secuencias de una o más muestras difieren respecto al genoma de referencia, típicamente en forma de SNPs (Single Nucleotide Polymorphisms) o indels.

Las variantes constituyen la base de prácticamente todos los análisis en genómica poblacional: estructura genética, diversidad, selección natural, demografía y flujo génico, entre otros.

En este curso abordaremos dos enfoques complementarios, que responden a distintos tipos de datos:
- **FreeBayes** ([Garrison & Marth, 2012](https://doi.org/10.48550/arXiv.1207.3907)) → datos de alta cobertura (WGS > 30–50X), con llamado explícito de genotipos (*hard genotypes*)
- **ANGSD** ([Korneliussen et al., 2014](https://doi.org/10.1186/s12859-014-0356-4)) → datos de baja cobertura (lcWGS), usando *genotype likelihoods* en lugar de genotipos fijos

---
## 1. Enfoques de llamado de variantes

### 1.1 Genotipos “duros” vs. Genotype Likelihoods

Antes de entrar en los comandos, es clave entender la diferencia conceptual entre ambos enfoques.

FreeBayes asume que:
- cada posición del genoma puede asignarse a un genotipo concreto (0/0, 0/1, 1/1)
- la cobertura es suficientemente alta como para distinguir señal biológica de ruido técnico

ANGSD, en cambio:
- no asigna genotipos directamente
- calcula la probabilidad de cada genotipo dado el conjunto de reads observados (estima *genotype likelihoods*)
- es ideal cuando la cobertura es baja (ej. < 10X), donde el llamado “duro” sería poco confiable

Esta distinción es fundamental y explica por qué no todos los datasets deben analizarse con el mismo pipeline, aun cuando el objetivo biológico sea similar.


### 1.2 Ambiente conda para Variant Calling (FreeBayes)

Usaremos un ambiente dedicado para evitar conflictos con el ambiente de mapeo.

```bash
conda deactivate
module purge
module load miniconda3/24.7.1-zen4-5

conda create -n droso_vc \
  -c conda-forge \
  -c bioconda \
  "freebayes>=1.3" \
  bcftools \
  samtools \
  parallel
```

Además de FreeBayes, bcftools y samtools, instalamos **GNU parallel**, que usaremos para analizar varias ventanas del genoma al mismo tiempo.

**¿Por qué `"freebayes>=1.3"`?** Si solo escribimos `freebayes`, conda puede elegir una versión muy antigua (1.0.2, de 2016) para que sea compatible con las versiones más nuevas de samtools y bcftools. Al indicar una versión mínima, obligamos a conda a buscar una combinación que incluya un FreeBayes actual. Es una buena práctica fijar las versiones de los programas clave de un análisis, porque así el resultado es reproducible. Las comillas son necesarias para que la terminal no interprete el símbolo `>` como una redirección.

Activamos el ambiente:

```bash
conda activate droso_vc
```

<details>
<summary><strong>Si no pudieron activar el ambiente</strong></summary>


**Solo en caso que solicite iniciar conda**, indicaremos `conda init`. Y luego, para poder activar ambientes conda en la sesión actual, recargamos la configuración del shell:

```bash
# Primero corremos
conda init

# Luego, usamos el comando
source ~/.bashrc
```

Tras estas instrucciones se pueden activar los ambientes nuevamente.

Si la instalación falla o tarda demasiado, pueden usar el ambiente que ya está instalado en la cuenta `student24`, indicando su ruta completa:

```bash
conda activate /home/courses/student24/.conda/envs/droso_vc
```

**Ojo:** el script `fbayes_droso.sbatch` activa el ambiente por su nombre (`conda activate droso_vc`). Si usan el ambiente de `student24`, cambien esa línea del script por la ruta completa de arriba.

</details>

### 1.3 ¿Qué hace FreeBayes?

FreeBayes es un variant caller haplotípico, lo que significa que:
- evalúa múltiples posiciones simultáneamente
- considera la información de reads pareados
- infiere variantes a nivel de haplotipos locales

A diferencia de enfoques más antiguos basados solo en pileup, FreeBayes modela explícitamente la variación genética esperada en poblaciones.

### 1.4 Preparación de archivos y rutas

Para realizar el llamado de variantes, utilizaremos un script de SLURM que procesará nuestras muestras de "alta cobertura". A diferencia del mapeo, donde procesamos muestra por muestra, en el llamado de variantes es común (y recomendado) realizar un llamado conjunto (joint calling), donde FreeBayes observa todas las muestras simultáneamente para aumentar la potencia estadística en sitios con baja cobertura en alguna muestra particular.

Cuando trabajamos con proyectos de genómica de poblaciones, el volumen de datos puede ser enorme. Si intentamos procesar todo el genoma en un solo hilo, el análisis podría tardar días y, si el sistema falla, perderíamos todo el progreso.

Para optimizar este proceso, utilizaremos una **estrategia por ventanas**:
1. División en ventanas: Dividiremos nuestro cromosoma en fragmentos o "ventanas" de un tamaño definido (ej. 150 kb).
2. Paralelización: Ejecutaremos FreeBayes sobre múltiples ventanas de forma simultánea. Por ejemplo, podemos procesar 10 ventanas a la vez, reduciendo drásticamente el tiempo total.
3. Concatenación: Una vez que todas las ventanas han terminado, uniremos los archivos resultantes para obtener un único VCF genómico.
4. Reanudable: Si el análisis se interrumpe, solo perdemos las ventanas que estaban en ejecución en ese momento, permitiéndonos retomar el trabajo sin empezar de cero.

Antes de lanzar el llamado de variantes, necesitamos preparar dos archivos de control que le indicarán a las herramientas qué muestras procesar y en qué regiones enfocarse.
1. Listado de muestras (BAM list): en lugar de escribir las rutas de cada muestra manualmente en el script, generaremos un archivo de texto que contenga las rutas absolutas de todos nuestros archivos BAM finales.

```bash
# Navegamos a nuestra carpeta de trabajo del Día 02
cd /home/courses/${USER}/Day02

# Listamos todos los archivos .bam y guardamos sus rutas
ls /home/courses/${USER}/Day02/MAP/bam/*.nodup.bam > /home/courses/${USER}/Day02/MAP/bam/bamlist.txt
```

2. Definición de regiones genómicas: utilizaremos el índice del genoma de referencia (.fai) que creamos para el mapeo para segmentar el cromosoma en ventanas de 150,000 pares de bases (150 kb). Para esto, empleamos un comando de `awk` que calcula las coordenadas de inicio y fin para cada segmento.

```bash
# Generamos el archivo de regiones
awk -v size=150000 '{ 
    for(i=0; i<$2; i+=size) { 
        j=i+size; 
        if(j>$2) j=$2; 
        printf "%s:%d-%d\n", $1, i+1, j 
    } 
}' /home/courses/${USER}/Day02/REF/Dsuzukii.chrNC_092080.1.fa.fai > /home/courses/${USER}/Day02/REF/regions.txt
```

¿Qué contiene regions.txt? Si revisamos este archivo con `head regions.txt`, veremos líneas con el formato Cromosoma:Inicio-Fin (por ejemplo, chrNC_092080.1:1-150000). Cada una de estas líneas es una de las ventanas definidas y será una tarea independiente para nuestro pipeline.


<details>
<summary><strong>Entendiendo el comando <code>awk</code></strong></summary>

El comando `awk` lee el archivo de índice del genoma (.fai), el cual tiene una estructura simple de columnas: la columna 1 es el nombre del cromosoma y la columna 2 es su longitud total en pares de bases.

```bash
chrNC_092080.1	26650000	16	80	81
```

Aquí el desglose paso a paso de `awk`:
- `-v size=150000`: Creamos una variable dentro de `awk` llamada `size`. Esto define el largo de nuestra ventana (150 kb). Si quisiéramos ventanas más grandes, solo cambiamos este número.
- `for(i=0; i<$2; i+=size)`: Este es un bucle (*loop*). Le dice a `awk`: "empieza en la posición 0 (`i=0`), y mientras no hayas llegado al final del cromosoma (`$2`, que es la longitud en la columna 2), avanza saltando de 150 kb en 150 kb".
- `j=i+size`: Aquí calculamos dónde termina cada ventana.
- `if(j>$2) j=$2`: Esta es una medida de seguridad. Si al sumar los 150 kb nos pasamos del final real del cromosoma, le decimos que el final de esa última ventana sea exactamente el final del cromosoma (`$2`).
- `printf "%s:%d-%d\n", $1, i+1, j`: Finalmente, imprimimos el resultado con el formato que FreeBayes necesita:
  - `%s`: El nombre del cromosoma (columna `$1`).
  - `:`: El separador.
  - `%d-%d`: Las coordenadas de inicio (`i+1`) y fin (`j`).
  - `\n`: Un salto de línea para que cada región quede en una fila distinta.

</details>

### 1.5 Ejecución de FreeBayes

Luego de construir los archivos accesorios (`bamlist.txt` y `regions.txt`) podemos hacer el llamado de variantes. Este paso es bastante demandante computacionalmente y es recomendable correrlo usarlo un script `sbatch`. En el directorio `Day02`→`scripts` está el documento `fbayes_droso.sbatch` que contiene las instrucciones para el mapeo. Primero, para ganar tiempo, lo lanzaremos como trabajo al clúster y después explicaremos su contenido.

```bash
cd /home/courses/$USER/Day02/scripts

# Veamos el contenido del directorio
ls

# Lancemos el trabajo
sbatch fbayes_droso.sbatch
```

Ahora analicemos el detalle del script, como ya vimos en el script de BWA-MEM2, la primera sección es la **cabecera y configuración del entorno**. Esta parte le indica al sistema operativo y al gestor de tareas (SLURM) cómo debe ejecutarse el script y qué recursos necesita. La segunda sección de **definición de rutas y organización**. En esta parte definimos las variables de entorno que el script utilizará. Luego, tenemos la sección de **carga de ambiente y gestión de software**.

Revisemos en detalle la **sección configuración de recursos**, en esta etapa vinculamos los recursos solicitados a SLURM con las herramientas de análisis en paralelo. A diferencia del mapeo, donde un solo proceso usa muchos hilos, aquí utilizaremos un enfoque de paralelismo masivo por tareas, donde dividimos el genoma en trozos pequeños (ventanas) y procesamos varios trozos simultáneamente.

```bash
THREADS=4
FLAGS="-K -C 1 -F 0.01 --limit-coverage 500"
```

El detalle de la gestión de recursos y parámetros es el siguiente:
- `THREADS=4`: Define el número de trabajos simultáneos que ejecutará GNU Parallel. Este valor es coherente con los 4 núcleos solicitados en `#SBATCH -c 4`. En este esquema, cada núcleo se encargará de procesar una ventana genómica independiente de forma completa. Al finalizar una ventana, el núcleo queda libre y parallel le asigna la siguiente automáticamente hasta agotar el archivo regions.txt.
- `FLAGS`: Aquí agrupamos los parámetros que controlan la sensibilidad del llamado de variantes en FreeBayes. Es importante recordar que **nuestros datos de *D. suzukii* son Pool-seq**: cada muestra no es un individuo, sino un *pool* (mezcla) de ADN de 50 a 100 moscas de una misma localidad.
  - `-K` (`--pooled-continuous`): Le indica a FreeBayes que cada muestra es un pool, por lo que no debe forzar genotipos diploides (0/0, 0/1, 1/1), sino estimar la **frecuencia** del alelo alternativo dentro de cada pool a partir del número de lecturas.
  - `-C 1`: Establece que se requiere al menos 1 lectura (read) apoyando el alelo alternativo, en al menos una muestra, para considerar el sitio.
  - `-F 0.01`: Define que el alelo alternativo debe estar en al menos el 1% de las lecturas de una muestra (pool) para ser considerado.
  - `--limit-coverage 500`: Es una medida de seguridad. Si una posición tiene una profundidad de lectura superior a 500x (lo cual suele ocurrir en regiones repetitivas o de baja complejidad), FreeBayes submuestrea las lecturas hasta ese límite. Esto evita que el script se quede "atrapado" durante horas procesando una sola región problemática.

<details>
<summary><strong>Nota sobre los parámetros de calidad</strong></summary>

Es importante notar que los parámetros definidos en la variable `FLAGS` han sido simplificados para fines pedagógicos. Debido a que en este taller trabajamos con un subconjunto reducido de datos (un solo cromosoma y datos filtrados), el uso de filtros extremadamente estrictos resultaría en la pérdida total de señales genómicas.

En el estudio real, se utilizaría una configuración mucho más rigurosa para asegurar la máxima confiabilidad en los SNPs detectados. Esta configuración debería considerar por lo menos:

```bash
FLAGS="-K -C 1 -F 0.01 -G 5 -E -1 --limit-coverage 500 -n 4 -m 30 -q 20"
```

El detalle de estos parámetros es:
- `-G 5` (Min sum of alt quals): Requiere que la suma de las calidades de las bases que soportan la variante sea al menos 5. Esto ayuda a descartar variantes que solo aparecen en bases de muy mala calidad.
- `-E -1` (`--haplotype-length -1`): Desactiva el agrupamiento de variantes cercanas en haplotipos (eventos complejos). Así, cada SNP o indel se reporta por separado, lo que simplifica los análisis poblacionales posteriores.
- `-n 4` (`--use-best-n-alleles`): Limita a los 4 mejores alelos el número de alelos que se evalúan en una posición. Esto evita que el programa consuma demasiada memoria intentando modelar demasiadas variantes raras en un solo sitio.
- `-m 30` (Min mapping quality): Excluye del análisis cualquier lectura que tenga una calidad de mapeo inferior a 30. Esto asegura que solo usemos lecturas que se alinearon de forma única y confiable en el genoma.
- `-q 20` (Min base quality): Solo considera bases con una calidad (Phred score) de al menos 20. Una base con Q20 tiene una probabilidad de error de 1 en 100.

En resumen: Mientras que en el taller priorizamos "ver resultados" para entender el flujo de trabajo, en una investigación real priorizamos la pureza de los datos para evitar falsos positivos que puedan arruinar las conclusiones biológicas.

</details>

---
Sección **llamado de variantes por ventana**, en esta etapa ejecutamos el análisis propiamente tal. Debido a que el llamado de variantes es una tarea computacionalmente intensiva, no procesamos el cromosoma completo de una sola vez, sino que utilizamos GNU Parallel para fragmentar el trabajo.

```bash
parallel -j "${THREADS}" --joblog "${LOGS}/parallel_jobs.log" "
    region_name=\$(echo {1} | sed 's/:/_/g; s/-/_/g')
    
    freebayes -f ${REF} -L ${BAMLIST} -r {1} ${FLAGS} | \
    bgzip -c > ${OUT_VCF}/ventana_\${region_name}.vcf.gz
    
    tabix -p vcf ${OUT_VCF}/ventana_\${region_name}.vcf.gz
" :::: "${REGIONS}"
```

El funcionamiento de este bloque tiene tres componentes clave:
- Gestión de tareas con GNU Parallel:
  - `-j "${THREADS}"`: Indica cuántas ventanas se procesan simultáneamente (en nuestro caso, 4).
  - `--joblog`: Crea un registro detallado que nos permite monitorear qué ventanas terminaron exitosamente y cuánto tiempo tomó cada una. Es fundamental para el diagnóstico de errores.
  - `:::: "${REGIONS}"`: Esta sintaxis le dice a parallel que lea el archivo regions.txt línea por línea. Cada línea (por ejemplo, chr1:1-150000) será enviada al comando como el argumento {1}.
- Procesamiento de cada ventana:
  - `region_name=...`: Transformamos el formato de la región (ej. de chr1:1-15000 a chr1_1_15000) para poder usarlo como un nombre de archivo válido y organizado.
  - `freebayes ... | bgzip -c`: Utilizamos un "pipe" (`|`) para conectar la salida de FreeBayes directamente con bgzip. Esto es extremadamente eficiente porque el archivo VCF (que es texto plano muy pesado) se comprime en tiempo real mientras se genera, ahorrando una enorme cantidad de espacio en el disco duro.
  - `> ...vcf.gz`: El resultado final de cada ventana es un archivo comprimido listo para ser indexado.
- Indexación inmediata (tabix):
  - Ejecutamos `tabix` justo después de crear cada archivo .vcf.gz. Esto genera un índice .tbi para cada ventana. Aunque parezca un paso extra, es necesario para que en el siguiente paso bcftools pueda unir los archivos de forma ultra rápida accediendo directamente a las coordenadas genómicas.


Sección **concatenación de resultados**, una vez que todas las ventanas individuales han sido procesadas exitosamente, procedemos a unirlas en un único archivo que represente el cromosoma completo. Este paso es similar a armar un rompecabezas donde cada pieza es una de las ventanas de 150 kb que procesamos anteriormente.

```bash
VCF_LIST="${OUT_VCF}/lista_ventanas.txt"
sed 's/[:-]/_/g; s#^#'"${OUT_VCF}"'/ventana_#; s#$#.vcf.gz#' "${REGIONS}" > "${VCF_LIST}"

VCF_FINAL="${OUT_VCF}/final_chr1_raw.vcf.gz"

bcftools concat -a -D -f "${VCF_LIST}" -Oz -o "${VCF_FINAL}"
bcftools index -t "${VCF_FINAL}"
```

El detalle de esta operación es el siguiente:
- `bcftools concat`: Es la herramienta estándar para unir archivos VCF. A diferencia de un comando `cat` normal, bcftools entiende la estructura del archivo (cabeceras y cuerpo) y asegura que el resultado sea un VCF válido.
  - `VCF_LIST` y `sed`: antes de concatenar, construimos una lista de las ventanas **en el mismo orden de `regions.txt`**, es decir, en orden genómico. No usamos `ventana_*.vcf.gz` porque el sistema operativo ordena los nombres alfabéticamente: `..._1050001_...` quedaría antes que `..._150001_...`.
  - `-f`: indica el archivo con la lista de VCF que se van a unir.
  - `-a` (`--allow-overlaps`): permite unir archivos cuyas posiciones podrían solaparse. Requiere que cada archivo tenga su índice `.tbi` (por eso indexamos cada ventana con `tabix`).
  - `-D` (`--remove-duplicates`): elimina variantes repetidas. Puede ocurrir que un indel que cruza el borde entre dos ventanas sea reportado en ambas.
  - `-Oz`: Indica que la salida debe ser comprimida en formato BGZF (Blocked GNU Zip Format). Este formato es esencial en bioinformática porque permite el acceso aleatorio al archivo sin tener que descomprimirlo entero.
- Indexado final (`bcftools index -t`): Generamos el índice .tbi para nuestro archivo final. Este índice es el que permite que herramientas de visualización como IGV o programas de filtrado posteriores carguen solo las regiones necesarias del archivo, haciendo que el análisis sea fluido incluso con archivos de varios gigabytes.


<details>
<summary><strong>El Filtrado de Calidad (Post-procesamiento)</strong></summary>

Tras obtener el archivo VCF concatenado, el siguiente paso en un flujo de trabajo real es el **Filtrado de Variantes**. El objetivo es eliminar falsos positivos causados por errores de secuenciación, mapeos ambiguos o sesgos en la preparación de las librerías. A continuación se muestra un filtrado con bcftools ajustado a **nuestros datos de práctica** (4 pools, un solo cromosoma y lecturas submuestreadas). Si les sobra tiempo, pueden correrlo sobre el VCF que copiaremos en la sección 1.6.

```bash
THREADS=4
IN="Dsuzukii_chr1_final.vcf.gz"
OUT="Dsuzukii_chr1_filtrado.vcf.gz"

bcftools view --threads "${THREADS}" -m2 -M2 -v snps -Ou "${IN}" \
| bcftools filter --threads "${THREADS}" -i '
    QUAL>20 &&
    INFO/NS>=4 &&
    INFO/DP>=8 && INFO/DP<=40 &&
    INFO/SAF[0]>0 && INFO/SAR[0]>0 &&
    INFO/RPR[0]>1 && INFO/RPL[0]>1 &&
    INFO/EPP[0]>0 &&
    INFO/SRP>0 &&
    ( (1.0*INFO/AO[0])/(INFO/AO[0]+INFO/RO) )>0.1 &&
    ( (1.0*INFO/AO[0])/(INFO/AO[0]+INFO/RO) )<0.9
' -Oz -o "${OUT}"

bcftools index -t "${OUT}"

# ¿Cuántos sitios había antes y cuántos quedaron?
bcftools view -H "${IN}" | wc -l
bcftools view -H "${OUT}" | wc -l
```

Explicación de los criterios de filtrado:
- Restricción de alelos (`-m2 -M2 -v snps`):
  - Nos quedamos únicamente con sitios bialélicos (solo dos alelos posibles) y que sean estrictamente SNPs. Esto facilita los análisis poblacionales posteriores.
- Calidad y representatividad (`QUAL>20 && INFO/NS>=4`):
  - `QUAL>20`: filtramos sitios con baja confianza estadística (escala Phred: QUAL 20 equivale a 1% de probabilidad de que el sitio no sea variable).
  - `NS>=4`: `NS` (*Number of Samples*) es el número de muestras con datos en el sitio. Como tenemos 4 pools, exigimos que los 4 tengan lecturas. Si falta información en uno de ellos, descartamos el sitio, porque no podríamos comparar sus frecuencias alélicas.
- Profundidad de lectura (`INFO/DP`, suma de las 4 muestras):
  - En nuestro VCF de práctica, la mediana de la profundidad total es de 13 lecturas por sitio (sumando los 4 pools), es decir, unas 3 lecturas por pool. Pueden comprobarlo con: `bcftools query -f '%INFO/DP\n' Dsuzukii_chr1_final.vcf.gz | sort -n | awk '{a[NR]=$1} END{print a[int(NR/2)]}'`. Ponemos un piso (`DP>=8`, unas 2 lecturas por pool) para evitar sitios con poco soporte y un techo (`DP<=40`, unas 3 veces la mediana) para evitar regiones repetitivas o duplicaciones colapsadas, donde lecturas de distintas partes del genoma se acumulan en un mismo lugar y generan falsos SNPs.
- Sesgo de hebra y posición (*strand & position bias*):
  - `SAF[0]>0 && SAR[0]>0`: exigimos que el alelo alternativo haya sido leído tanto en la hebra *forward* (SAF) como en la *reverse* (SAR). Si solo aparece en una hebra, es probable que sea un artefacto técnico.
  - `RPR[0]>1 && RPL[0]>1`: exigimos que haya lecturas con el alelo alternativo que se ubiquen tanto a la derecha (RPR) como a la izquierda (RPL) de la posición. Si el alelo siempre aparece en un mismo extremo de las lecturas, suele tratarse de errores en los bordes del alineamiento.
  - `EPP[0]>0` y `SRP>0`: son puntajes de sesgo en escala Phred que calcula FreeBayes (EPP para la posición del alelo alternativo dentro de las lecturas y SRP para el balance de hebras del alelo de referencia). Aquí solo exigimos que estén calculados; en un estudio real se descartan los sitios con valores altos, que indican sesgo.
- Frecuencia alélica mínima (filtro tipo MAF):
  - `AO/(AO+RO) > 0.1` y `< 0.9`: calculamos la proporción de lecturas con el alelo alternativo (AO) respecto del total (AO + RO), considerando las 4 muestras. Con una profundidad total de entre 8 y 40 lecturas, un 10% equivale a entre 1 y 4 lecturas: por debajo de eso es difícil distinguir una variante real de un error de secuenciación. El límite superior (90%) elimina sitios donde casi todas las lecturas tienen el alelo alternativo, que no son informativos (o reflejan un error en la referencia).

<details>
<summary><strong>¿Cómo serían estos filtros en un estudio real?</strong></summary>

Los valores que usamos están ajustados a nuestros datos de práctica, que son una pequeña parte de lo que realmente secuenciamos. En un estudio completo (por ejemplo, unos 36 pools de distintas localidades, el genoma completo y mayor cobertura) los umbrales cambian. Un ejemplo de cómo podrían quedar:

```bash
    QUAL>20 &&
    INFO/NS>=35 &&                  # al menos 35 de los 36 pools con datos
    INFO/DP>100 && INFO/DP<5000 &&  # profundidad total sumando todos los pools
    ...
    AO/(AO+RO) > 0.01 && < 0.99     # con miles de lecturas, el 1% ya son decenas de lecturas
```

La lógica es siempre la misma: los umbrales de **NS** dependen del número de muestras, los de **DP** de la cobertura media (piso para descartar sitios con poco soporte y techo de 2 a 3 veces la media), y el de **frecuencia** del número de lecturas que representa ese porcentaje. Por eso, antes de filtrar siempre conviene revisar la distribución de la profundidad (por ejemplo, con `bcftools query -f '%INFO/DP\n'`) en lugar de copiar umbrales de otro estudio.

</details>

Conclusión: Filtrar un VCF es un equilibrio constante entre Sensibilidad (no perder variantes reales) y Especificidad (no incluir errores). Bien elegidos, estos filtros aseguran que los SNPs analizados representen la biología de *Drosophila suzukii* y no artefactos técnicos.

</details>

### 1.6 Exploración del VCF

Dado que el análisis de variantes es un proceso computacionalmente demandante y el tiempo del taller es limitado, no esperaremos a que los trabajos terminen de procesarse en el clúster. Para avanzar a la etapa de exploración y filtrado, procederemos a cancelar nuestras tareas actuales y a utilizar un conjunto de datos pre-calculado que representa el análisis completo.

1. Cancelar el trabajo actual: Identifica el JOBID de las tareas y las detendremos para liberar los recursos del nodo:

```bash
# Reemplaza <JOBID> con el número de tu trabajo
scancel <JOBID>
```

2. Sincronizar datos desde el Backup: Utilizaremos los resultados finales generados previamente para asegurar que todos trabajemos sobre la misma base de datos. Cabe mencionar que este VCF fue generado con el script que usamos.

```bash
cp -r \
  /home/courses/student24/Day02_Backup/VCF \
  /home/courses/${USER}/Day02/
```

Ahora exploraremos el VCF con bcftools, para evitar sorpresas lo haremos en un nodo de cómputo, así que pediremos recursos a SLURM.

```bash
srun --partition=mi100 --reservation=mi100_genom --nodes=1 --cpus-per-task=4 --time=04:00:00 --mem=8G --pty bash
```

Antes de usar los comandos de bcftools, tenemos que activar el ambiente que contiene a la herramienta, y navegar a la carpeta donde está el VCF.

```bash
conda activate droso_vc

cd /home/courses/${USER}/Day02/VCF
```

Una vez dentro de la sesión interactiva de srun y con el ambiente activado, utilizaremos bcftools para interrogar al archivo.
**Nota:** al usar bcftools con este VCF aparecerá la advertencia `[W::bcf_hdr_check_sanity] GQ should be declared as Type=Integer`. Es inofensiva: FreeBayes declara el campo GQ de una forma que no sigue exactamente la especificación del formato VCF, y bcftools solo nos avisa.

1. Ver el encabezado (Header): El encabezado contiene los metadatos: los comandos usados, la referencia y, lo más importante, la definición de todas las etiquetas (como DP, QUAL, AO).

```bash
# -h muestra solo el encabezado
bcftools view -h Dsuzukii_chr1_final.vcf.gz | less -S
```

2. Ver los registros de variantes: Para examinar los datos propiamente tales (los SNPs), usamos el comando sin el flag -h. Usamos less -S para poder desplazarnos horizontalmente sin que las líneas se corten.

```bash
# -H omite el encabezado para ir directo a los datos
bcftools view -H Dsuzukii_chr1_final.vcf.gz | less -S
```

3. Resumen estadístico (Stats): Antes de mirar línea por línea, es mejor tener una visión global: ¿Cuántos SNPs hay? ¿Cuál es la calidad promedio? ¿Cuántas transiciones y transversiones?

```bash
# Generar un reporte estadístico rápido
bcftools stats Dsuzukii_chr1_final.vcf.gz > stats.txt

# Ver el resumen de tipos de variantes y recuentos
grep ^SN stats.txt
```

4. Consultar regiones específicas: Si queremos ver qué está pasando en una coordenada exacta del cromosoma (por ejemplo, entre la base 1.000.000 y 1.050.000):

```bash
# El flag -r permite filtrar por región instantáneamente gracias al índice .tbi
bcftools view -r chrNC_092080.1:1000000-1050000 Dsuzukii_chr1_final.vcf.gz | bcftools view -H | wc -l
```

5. Extraer información específica (Query): Este comando es útil para "limpiar" la vista. Si solo queremos ver la posición, el alelo de referencia, el alternativo y la profundidad total (DP):

```bash
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/DP\n' Dsuzukii_chr1_final.vcf.gz | head -n 20
```

6. Extraer información específica (Query): incluyendo más información:

```bash
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/DP[\t%GT\t%DP\t%AD\t%RO\t%QR\t%AO\t%QA\t%GL]\n' Dsuzukii_chr1_final.vcf.gz | head -n 1
```

| Etiqueta | Nombre completo | Descripción |
| :------: | :-------------: | :---------: |
| GT | Genotype | El genotipo asignado (`0/0`, `0/1`, `1/1`). **En datos Pool-seq este campo no representa el genotipo de un individuo**; la información útil es la frecuencia del alelo en el pool, que se calcula con AO / (AO + RO) |
| DP | Read Depth | Cobertura total de reads en esta posición para la muestra |
| AD | Allele Depth | Profundidad por alelo. Se reporta como: `n_reads_Ref`, `n_reads_Alt` |
| RO | Reference Observation | Número de reads que apoyan al alelo de la Referencia |
| AO | Alternate Observation | Número de reads que apoyan al alelo Alternativo |
| QR | Quality Reference | Suma de las calidades de base (Phred) de los reads de referencia |
| QA | Quality Alternate | Suma de las calidades de base de los reads alternativos |
| GL | Genotype Likelihood | Probabilidades de los genotipos (RR, RA, AA) en escala log10​ |
