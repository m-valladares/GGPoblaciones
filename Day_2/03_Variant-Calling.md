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

Usaremos un ambiente dedicado para evitar conflictos con el ambiente de mapeo. **Esta vez no lo instalaremos en cada cuenta:** crear el mismo ambiente en todas las cuentas a la vez genera tantas solicitudes al clúster que este cierra las sesiones. Por eso el ambiente está instalado una sola vez en la cuenta `student24` y todos lo usaremos desde ahí, indicando su ruta completa (tienen permiso de lectura, no de escritura).

```bash
conda deactivate
module purge
module load miniconda3/24.7.1-zen4-5
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /home/courses/student24/.conda/envs/droso_vc
```

Comprobemos que las herramientas responden:

```bash
freebayes --version
bcftools --version | head -1
samtools --version | head -1
```

Deberían ver, por ejemplo, `version:  v1.3.10` para FreeBayes. El script `fbayes_droso.sbatch` ya activa este mismo ambiente por su ruta, así que no tienen que modificarlo.

**Ojo con los comentarios en zsh:** si están en el nodo de login (zsh) y copian una línea que termina en un comentario (`# ...`), zsh le pasa el comentario al comando como si fuera un argumento, y `conda activate` responde `activate does not accept more than one argument`. Copien la línea sin el comentario. Dentro de un `srun --pty bash` o de un script `sbatch` (bash) no pasa.

<details>
<summary><strong>Cómo se creó este ambiente (referencia, no lo ejecuten durante el curso)</strong></summary>

El ambiente se creó una vez, desde un nodo de cómputo, con:

```bash
conda create -n droso_vc \
  -c conda-forge \
  -c bioconda \
  "freebayes>=1.3" \
  bcftools \
  samtools \
  parallel
```

Además de FreeBayes, bcftools y samtools, incluye **GNU parallel**, que usaremos para analizar varias ventanas del genoma al mismo tiempo.

**¿Por qué `"freebayes>=1.3"`?** Si solo escribimos `freebayes`, conda puede elegir una versión muy antigua (1.0.2, de 2016) para que sea compatible con las versiones más nuevas de samtools y bcftools. Al indicar una versión mínima, obligamos a conda a buscar una combinación que incluya un FreeBayes actual. Es una buena práctica fijar las versiones de los programas clave de un análisis, porque así el resultado es reproducible. Las comillas son necesarias para que la terminal no interprete el símbolo `>` como una redirección.

Para compartir un ambiente así con otras cuentas del mismo grupo, el dueño le da permiso de lectura al grupo (`chmod -R g+rX,g-w` sobre la carpeta del ambiente y `g+rx` sobre `~/.conda` y `~/.conda/envs`). En sus propios proyectos, pueden crear este ambiente en su cuenta con el comando de arriba.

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

Antes de lanzarlo, copiemos la versión actualizada del script desde la cuenta `student24` (activa el ambiente compartido de la sección 1.2). Si ya tenían una copia, esta la reemplaza:

```bash
cp /home/courses/student24/Day02/scripts/fbayes_droso.sbatch /home/courses/$USER/Day02/scripts/
```

```bash
cd /home/courses/$USER/Day02/scripts

# Veamos el contenido del directorio
ls

# Comprobemos que el script usa el ambiente de student24
grep "conda activate" fbayes_droso.sbatch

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
  - `-K` (`--pooled-continuous`): Es el modo de FreeBayes pensado para pools cuando no se conoce (o no se quiere modelar) el número exacto de copias del genoma en cada muestra. Le indica que reporte **todos los alelos que pasen los filtros de entrada** (`-C`, `-F`), independientemente del genotipo que resulte del modelo. Es decir, FreeBayes actúa como un llamador basado en **frecuencias de observación** y no en genotipos. Los campos `GT`, `GQ` y `GL` se siguen escribiendo con forma diploide, pero en nuestro caso no tienen sentido biológico (ver sección 1.6).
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

Antes de usar los comandos de bcftools, tenemos que activar el ambiente que contiene a la herramienta, y navegar a la carpeta donde está el VCF. Como es una sesión nueva, primero cargamos Miniconda y habilitamos `conda activate` (igual que en Day02_01):

```bash
module purge
module load miniconda3/24.7.1-zen4-5
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /home/courses/student24/.conda/envs/droso_vc

cd /home/courses/${USER}/Day02/VCF
```

Una vez dentro de la sesión interactiva de srun y con el ambiente activado, utilizaremos bcftools para interrogar al archivo.
**Nota:** al usar bcftools con este VCF aparecerá la advertencia `[W::bcf_hdr_check_sanity] GQ should be declared as Type=Integer`. Es inofensiva: FreeBayes declara el campo GQ de una forma que no sigue exactamente la especificación del formato VCF, y bcftools solo nos avisa.

Este es el VCF **crudo**: contiene todo lo que FreeBayes reportó, sin ningún filtro. Recorrerlo nos ayudará a entender por qué el filtrado (sección 1.5) es imprescindible.

#### Antes de empezar: un VCF de Pool-seq no es un VCF "típico"

El formato VCF fue pensado para **individuos**: cada columna de muestra es una persona, una planta o una mosca, y su genotipo (`0/0`, `0/1`, `1/1`) dice cuántas copias del alelo alternativo tiene. La mayoría de los tutoriales, programas y filtros que encontrarán en internet suponen esto.

En nuestro caso, **cada columna es una población**: un pool con el ADN de 50 a 100 moscas mezclado antes de secuenciar. Eso cambia qué información del VCF tiene sentido:

| | VCF de individuos | VCF de Pool-seq (el nuestro) |
|:--|:--|:--|
| Cada columna de muestra es... | un individuo | una población (pool) |
| Lo que medimos en cada sitio | el **genotipo** del individuo | la **frecuencia alélica** de la población |
| Dónde está esa información | `GT`, `GQ`, `GL` | `RO` y `AO` (o `AD`): frecuencia = `AO / (AO + RO)` |
| `GT`, `GQ`, `GL`, `AC`, `AF`, `AN` | Útiles | **No usar.** FreeBayes los escribe igual por compatibilidad con el formato, pero suponen un individuo diploide. |
| Precisión depende de... | la profundidad del individuo | la profundidad **y** el número de individuos del pool (dos niveles de muestreo) |
| Haplotipos y desequilibrio de ligamiento | Se pueden estimar | No se pueden: al mezclar el ADN se pierde qué alelos estaban juntos en cada mosca |
| Alelos raros | Se detectan desde una copia | Un alelo en 1 de 100 moscas puede no aparecer o confundirse con un error |
| Programas para el análisis siguiente | PLINK, ADMIXTURE, STRUCTURE, VCFtools... | Programas específicos de Pool-seq: `poolfstat`, `BayPass`, `PoPoolation2`, `grenedalf`... |

En la práctica, esto significa que:

1. **Leemos conteos, no genotipos.** Las columnas importantes son `RO` y `AO` de cada pool. Con ellas calculamos la frecuencia alélica de cada población, que es la unidad de análisis de la genómica de poblaciones con Pool-seq.
2. **Filtramos de otra forma.** No usamos filtros por calidad de genotipo (`GQ`) ni por equilibrio de Hardy-Weinberg, que son estándar en VCF de individuos. En cambio, filtramos por profundidad de cada sitio, por número de pools con datos (`NS`) y por frecuencia `AO/(AO+RO)`, como hicimos en la sección 1.5.
3. **Necesitamos los tamaños de los pools.** Los programas de Pool-seq piden, además del VCF, cuántos cromosomas haploides hay en cada pool (el archivo `pool_sizes.tsv` que vimos en Day01_03: 100 moscas = 200). Con eso corrigen el muestreo de individuos al armar el pool.
4. **Siempre conviene decirlo explícitamente.** Al compartir o publicar un VCF de Pool-seq, hay que indicar que las columnas son pools, para que nadie lea `0/1` como un heterocigoto.

<details>
<summary><strong>¿Qué hace la opción <code>-K</code> de FreeBayes si igual aparece <code>GT</code>?</strong></summary>

Con `-K` (`--pooled-continuous`), FreeBayes reporta **todos los alelos que pasan los filtros de entrada** (en nuestro caso `-C 1` y `-F 0.01`), sin importar qué genotipo resulte del modelo. Así se comporta como un llamador basado en **frecuencias de observación**, que es lo que necesitamos en Pool-seq, donde no sabemos cuántas copias de cada alelo hay realmente en el pool.

Sin embargo, el modelo de genotipos de FreeBayes sigue funcionando con su ploidía por defecto (2), así que igual escribe `GT`, `GQ` y `GL` con forma diploide. Son un subproducto del formato y **no describen la población**. Por eso, al leer los datos por muestra (punto 6), nos fijaremos en `RO` y `AO`.

FreeBayes tiene otra opción para pools, `-J` (`--pooled-discrete`), que sí modela genotipos dentro del pool, pero exige indicar con `--ploidy` el número de copias del genoma en cada muestra (por ejemplo, 200 para un pool de 100 moscas diploides). Es más costosa computacionalmente, y por eso en estudios con muchos pools grandes se suele preferir `-K` y dejar el modelado de frecuencias para programas especializados como `poolfstat` o `BayPass`.

El paper de Camus *et al.* (2025) en el que se basa nuestro estudio combina ambos tipos de datos: pools (Pool-seq) e individuos (Ind-seq) en un mismo análisis, usando una versión de BayPass adaptada para eso. Es un buen ejemplo de que la distinción importa: cada tipo de dato aporta su información de forma diferente.

</details>

#### 1. Ver el encabezado (*header*)

El encabezado contiene los metadatos: los comandos usados, la referencia y, lo más importante, la **definición de todas las etiquetas** (como DP, QUAL, AO) que aparecen después en los datos.

```bash
# -h muestra solo el encabezado
bcftools view -h Dsuzukii_chr1_final.vcf.gz | less -S
```

Para salir de `less` presionen `q`. Las líneas del encabezado comienzan con `##` y tienen tres tipos principales:

```text
##INFO=<ID=MQM,Number=A,Type=Float,Description="Mean mapping quality of observed alternate alleles">
##FORMAT=<ID=AO,Number=A,Type=Integer,Description="Alternate allele observation count">
##bcftools_concatCommand=concat -f resultado_completo/lista_vcfs.txt -a -Oz -o resultado_completo/Dsuzukii_chr1_final.vcf.gz; Date=Mon Jan 12 23:02:14 2026
#CHROM  POS  ID  REF  ALT  QUAL  FILTER  INFO  FORMAT  SRR10260022  SRR10260016  SRR10260014  DSTEMU01
```

- `##INFO`: etiquetas que describen el **sitio** (sumando todas las muestras). Van en la columna 8.
- `##FORMAT`: etiquetas que describen cada **muestra** en ese sitio. Van en las columnas 10 en adelante.
- `##bcftools_...Command`: la historia del archivo, como las líneas `@PG` del BAM. Aquí vemos cuándo y cómo se concatenaron las ventanas, y también queda registrado nuestro propio `bcftools view -h`.
- `#CHROM ...`: la última línea del encabezado tiene los nombres de las columnas. Las últimas cuatro son nuestras muestras, en el orden en que aparecerán sus datos.

<details>
<summary><strong>¿Cómo leer una definición <code>##INFO</code> o <code>##FORMAT</code>?</strong></summary>

Cada definición tiene cuatro partes:

| Parte | Ejemplo | Significado |
|:--|:--|:--|
| `ID` | `MQM` | Nombre corto de la etiqueta, el que aparece en los datos. |
| `Number` | `A`, `R`, `G`, `1` | Cuántos valores tiene: `1` = un valor; `A` = uno por cada alelo **alternativo**; `R` = uno por cada alelo, **incluida la referencia**; `G` = uno por cada **genotipo** posible. |
| `Type` | `Integer`, `Float`, `String` | Tipo de dato: entero, decimal o texto. |
| `Description` | `"Mean mapping quality of observed alternate alleles"` | Qué significa, en palabras. |

Por eso, en un sitio con dos alelos alternativos (`ALT=G,T`), las etiquetas con `Number=A` tienen dos valores separados por coma (por ejemplo `AO=1,1`). Y la advertencia `GQ should be declared as Type=Integer` que vimos antes viene justamente de esta línea: FreeBayes declaró `GQ` como `Float`.

</details>

<details>
<summary><strong>Las etiquetas INFO de FreeBayes más útiles</strong></summary>

FreeBayes reporta muchas etiquetas. Estas son las que más usaremos o veremos en los filtros. Para varias existe una versión para el alelo alternativo y otra para la referencia (terminada en `R`, por ejemplo `MQM`/`MQMR`).

| Etiqueta | Significado | ¿Para qué sirve? |
|:--|:--|:--|
| `DP` | Profundidad total en el sitio (todas las muestras) | Filtrar sitios con poca cobertura o con cobertura excesiva (repetidos). |
| `RO` / `AO` | Lecturas que apoyan la referencia / el alternativo | Calcular la frecuencia alélica: `AO / (AO + RO)`. |
| `NS` | Número de muestras con datos | Exigir que todos los pools tengan información. |
| `TYPE` | Tipo de variante: `snp`, `mnp`, `ins`, `del`, `complex` | Quedarnos solo con SNPs. |
| `NUMALT` | Número de alelos alternativos | Identificar sitios multialélicos. |
| `MQM` / `MQMR` | MAPQ promedio de las lecturas con el alternativo / la referencia | Si `MQM` es mucho menor que `MQMR`, el alternativo viene de lecturas mal ubicadas. |
| `SAF` / `SAR` | Lecturas con el alternativo en la hebra *forward* / *reverse* | Detectar sesgo de hebra. |
| `SRP`, `SAP` | Sesgo de hebra para referencia / alternativo (escala Phred) | Valores altos = sesgo, probable artefacto. |
| `RPL` / `RPR` | Lecturas con el alternativo a la izquierda / derecha de la posición | Detectar sesgo de posición. |
| `EPP`, `EPPR` | Sesgo de que el alelo aparezca en los extremos de las lecturas (Phred) | Valores altos = el alelo aparece solo en los bordes, típico de errores. |
| `AB` | Balance alélico en heterocigotos | Pensado para individuos diploides; poco útil en Pool-seq. |
| `PAIRED` / `PAIREDR` | Proporción del alelo apoyada por pares bien mapeados | Valores bajos sugieren problemas de mapeo. |
| `AC`, `AF`, `AN` | Conteo, frecuencia y número de alelos **según los genotipos llamados** | En Pool-seq **no** representan la frecuencia del pool (ver abajo). |
| `CIGAR` | Cómo se alinea el alelo alternativo con la referencia | `1X` = 1 base distinta; más complejo en indels y MNPs. |

Para ver la definición completa de cualquier etiqueta: `bcftools view -h Dsuzukii_chr1_final.vcf.gz | grep "ID=MQM,"`.

</details>

#### 2. Ver los registros de variantes

Para examinar los datos propiamente tales, usamos `-H`. Con `less -S` podemos desplazarnos horizontalmente (flechas izquierda/derecha) sin que las líneas se corten.

```bash
# -H omite el encabezado para ir directo a los datos
bcftools view -H Dsuzukii_chr1_final.vcf.gz | less -S
```

Las primeras líneas se ven así (acortamos la columna INFO):

```text
#CHROM          POS   ID  REF            ALT                                  QUAL         FILTER  INFO
chrNC_092080.1  3186  .   A              C                                    0.000706478  .       AB=0.25;AC=1;AF=0.125;AN=8;AO=1;DP=14;...;MQM=35;MQMR=36.7692;NS=4;...
chrNC_092080.1  3198  .   G              C                                    0.000201139  .       AB=0;AC=0;AF=0;AN=8;AO=1;DP=22;...
chrNC_092080.1  3251  .   A              G,T                                  8.49322e-09  .       AO=1,1;DP=59;...
chrNC_092080.1  3275  .   CATAGCC        CAACC,CATAGCGCC,TATAGCC,...(9 ALT)    4.45721e-05  .       ...
chrNC_092080.1  3301  .   GGAACAAGGG     AGAATAAAGG,AGAACACGGG,...(11 ALT)     139.034      .       ...
```

| Columna | Ejemplo | Significado |
|:--|:--|:--|
| `CHROM`, `POS` | `chrNC_092080.1`, `3186` | Cromosoma y posición (base 1). |
| `ID` | `.` | Identificador de la variante en una base de datos (por ejemplo dbSNP); `.` = sin identificador. |
| `REF` / `ALT` | `A` / `C` | Alelo de la referencia y alelo(s) alternativo(s). |
| `QUAL` | `0.000706478` | Confianza (escala Phred) en que el sitio **es variable**. QUAL 20 = 99 %; QUAL 0,0007 = prácticamente ninguna confianza. |
| `FILTER` | `.` | Resultado de filtros; `.` = no se ha aplicado ninguno. Por eso este VCF es "crudo". |
| `INFO` | `DP=14;AO=1;...` | Etiquetas del sitio, separadas por `;`. |
| `FORMAT` + muestras | `GT:GQ:DP:AD:...` y luego un bloque por muestra | Los datos de cada pool (ver punto 6). |

**Lo que nos dicen estas primeras líneas:**

- Casi todos estos sitios tienen **QUAL cercano a 0** y **AO=1**: una sola lectura, en una sola muestra, muestra un alelo distinto. Lo más probable es que sea un **error de secuenciación**. Esto es esperable con los parámetros que usamos: `-K` reporta todos los alelos que pasen los filtros de entrada, y con `-C 1` basta **una** lectura con el alelo alternativo. FreeBayes está diseñado así a propósito: reporta registros aunque tengan muy baja probabilidad de ser variables, esperando que el usuario los filtre después.
- Los sitios **3275, 3288 y 3301** tienen variantes "complejas" con muchos alelos alternativos distintos (9 a más de 10 por sitio). Están en la misma **región repetida en tándem** (`...CATAGCCCTAACAGTGGCCTTAA...`) donde vimos lecturas con MAPQ bajo al inspeccionar el BAM (Day02_02). Cuando las lecturas no están bien ubicadas, el llamado de variantes se llena de alelos espurios, aunque alguno tenga QUAL alto (139 en el sitio 3301).
- **La lección:** un VCF crudo es una lista de *candidatos*, no de variantes. El filtrado no es opcional.

#### 3. Resumen estadístico (*stats*)

Antes de mirar línea por línea, es mejor tener una visión global: ¿cuántos SNPs hay? ¿cuál es la calidad? ¿cuántas transiciones y transversiones?

```bash
# Generar un reporte estadístico rápido
bcftools stats Dsuzukii_chr1_final.vcf.gz > stats.txt

# Ver el resumen de tipos de variantes y recuentos
grep ^SN stats.txt
```

```text
SN  0  number of samples:                 4
SN  0  number of records:                 2219853
SN  0  number of no-ALTs:                 0
SN  0  number of SNPs:                    1977322
SN  0  number of MNPs:                    479022
SN  0  number of indels:                  132369
SN  0  number of others:                  111124
SN  0  number of multiallelic sites:      538022
SN  0  number of multiallelic SNP sites:  89994
```

| Línea | Significado |
|:--|:--|
| `records` | Filas (sitios) del VCF: 2,2 millones en un cromosoma de 26,65 Mb, es decir, **un "sitio variable" cada ~12 pb**. Es muchísimo: la mayoría son errores. |
| `SNPs` | Filas con al menos un alelo que cambia una sola base. |
| `MNPs` | *Multi-Nucleotide Polymorphisms*: varias bases contiguas cambiadas a la vez (por ejemplo `CC>TT`). |
| `indels` | Inserciones o deleciones. |
| `others` | Variantes complejas que combinan tipos (por ejemplo `ACT>TCGA`). |
| `multiallelic sites` | Sitios con más de un alelo alternativo. |

Una fila puede contarse en varias categorías (si tiene un alelo SNP y otro indel, suma en ambas), por eso los totales no cuadran con `records`.

<details>
<summary><strong>Otras secciones de <code>stats.txt</code>: Ts/Tv, singletons y calidad</strong></summary>

Pueden ver cada sección con `grep`:

```bash
grep ^TSTV stats.txt
grep ^SiS  stats.txt
grep ^QUAL stats.txt | head -n 5
```

**Ts/Tv (transiciones/transversiones).**

```text
TSTV  0  857318  987911  0.87  ...
```

- Una **transición** cambia una purina por otra (A↔G) o una pirimidina por otra (C↔T). Una **transversión** cambia una purina por una pirimidina (A↔C, A↔T, G↔C, G↔T).
- Hay 4 transiciones posibles y 8 transversiones. Si las "variantes" fueran **errores al azar**, esperaríamos Ts/Tv ≈ 0,5.
- En las variantes **reales**, por razones bioquímicas, las transiciones son más frecuentes: en genomas de *Drosophila* el Ts/Tv suele estar por sobre 1, típicamente cerca de 2 en SNPs de buena calidad.
- **Nuestro VCF crudo tiene Ts/Tv = 0,87**: está mucho más cerca de lo esperado por azar que de lo esperado para variantes reales. Esto confirma que el VCF crudo está dominado por errores. Es un buen indicador para revisar **después** de filtrar: si el filtrado funcionó, el Ts/Tv debería subir.

**Singletons.**

```text
SiS  0  1  1004363  ...
```

Un millón de SNPs (la mitad del total) tienen el alelo alternativo **en un solo genotipo llamado** (AC=1). La mayoría corresponde a lo que vimos en las primeras líneas: una lectura aislada con una base distinta.

**Calidad.**

```text
QUAL  0  0.0  808908  ...
QUAL  0  0.1  103380  ...
QUAL  0  0.2  59946   ...
```

La sección `QUAL` es un histograma: cuántos SNPs hay en cada valor de calidad. **Más de 800.000 SNPs tienen QUAL menor a 0,1**, y la gran mayoría tiene QUAL bajo 20. Solo una pequeña fracción supera el umbral `QUAL>20` que usamos al filtrar. Con todos los filtros, de los ~2,2 millones de registros quedan del orden de **68 mil SNPs bialélicos** de buena calidad.

**AF.** La sección `AF` agrupa los SNPs por frecuencia alélica, pero esa frecuencia se calcula a partir de los **genotipos** (campo `GT`), que en Pool-seq no tienen sentido biológico (ver punto 6). Para Pool-seq usaremos `AO / (AO + RO)`.

Si quieren gráficos de estas estadísticas, `bcftools` incluye `plot-vcfstats` (requiere Python con matplotlib), que genera un PDF a partir de `stats.txt`.

</details>

#### 4. Consultar regiones específicas

Si queremos ver qué está pasando en una zona exacta del cromosoma (por ejemplo, entre la base 1.000.000 y 1.050.000):

```bash
# El flag -r permite filtrar por región instantáneamente gracias al índice .tbi
bcftools view -r chrNC_092080.1:1000000-1050000 Dsuzukii_chr1_final.vcf.gz | bcftools view -H | wc -l
```

Resultado: `3930` registros en 50 kb, es decir, uno cada ~13 pb, la misma densidad que en todo el cromosoma. Gracias al índice `.tbi`, bcftools salta directamente a esa región sin leer el resto del archivo. Prueben repetir el conteo sobre el VCF filtrado para comparar.

#### 5. Extraer información específica (*query*)

`bcftools query` imprime solo las columnas que pedimos, en el formato que pedimos. Cada `%ETIQUETA` es un campo, `\t` es una tabulación y `\n` un salto de línea. Si solo queremos ver la posición, el alelo de referencia, el alternativo y la profundidad total (DP):

```bash
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/DP\n' Dsuzukii_chr1_final.vcf.gz | head -n 20
```

```text
chrNC_092080.1  3186  A  C    14
chrNC_092080.1  3198  G  C    22
chrNC_092080.1  3199  G  T    22
...
chrNC_092080.1  3251  A  G,T  59
...
```

Al final aparecerá `[query_vcf] Error: cannot write to standard output`. Igual que el *broken pipe* de samtools, **no es un error real**: `head` cortó la salida después de 20 líneas y bcftools avisa que ya no pudo seguir escribiendo.

#### 6. Extraer información por muestra

Lo que está entre corchetes `[ ]` se repite **para cada muestra**, en el orden del encabezado (SRR10260022, SRR10260016, SRR10260014, DSTEMU01):

```bash
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/DP[\t%GT\t%DP\t%AD\t%RO\t%QR\t%AO\t%QA\t%GL]\n' Dsuzukii_chr1_final.vcf.gz | head -n 1
```

Ordenado como tabla, el primer sitio (posición 3186, `A`→`C`, DP total = 14) se ve así:

| Muestra | GT | DP | AD | RO | QR | AO | QA | GL (0/0, 0/1, 1/1) |
|:--|:--:|:--:|:--:|:--:|:--:|:--:|:--:|:--|
| SRR10260022 | 0/0 | 2 | 2,0 | 2 | 74 | 0 | 0 | 0, −0,60, −5,02 |
| SRR10260016 | 0/0 | 4 | 4,0 | 4 | 125 | 0 | 0 | 0, −1,20, −10,08 |
| SRR10260014 | **0/1** | 4 | 3,1 | 3 | 111 | **1** | **13** | −0,09, **0**, −6,32 |
| DSTEMU01 | 0/0 | 4 | 4,0 | 4 | 148 | 0 | 0 | 0, −1,20, −12,51 |

| Etiqueta | Nombre completo | Descripción |
|:--|:--|:--|
| GT | Genotype | El genotipo asignado (`0/0`, `0/1`, `1/1`). **En datos Pool-seq este campo no representa el genotipo de un individuo**; la información útil es la frecuencia del alelo en el pool, que se calcula con AO / (AO + RO). |
| DP | Read Depth | Cobertura total de reads en esta posición para la muestra. |
| AD | Allele Depth | Profundidad por alelo. Se reporta como: `n_reads_Ref`, `n_reads_Alt`. |
| RO | Reference Observation | Número de reads que apoyan al alelo de la referencia. |
| AO | Alternate Observation | Número de reads que apoyan al alelo alternativo. |
| QR | Quality Reference | Suma de las calidades de base (Phred) de los reads de referencia. |
| QA | Quality Alternate | Suma de las calidades de base de los reads alternativos. |
| GL | Genotype Likelihood | Verosimilitud de cada genotipo posible (0/0, 0/1, 1/1) en escala log10. |

**Leyendo este sitio:**

- Solo `SRR10260014` tiene el alelo `C`, en **1 de 4 lecturas** (`AO=1`, `RO=3`).
- Esa única lectura tiene `QA=13`: como `QA` es la **suma** de calidades y hay una sola lectura, esa base tiene calidad Q13 (~5 % de probabilidad de error). Las bases de referencia, en cambio, promedian ~Q37 (`QR=111` / 3 lecturas). Todo apunta a un error de secuenciación.
- FreeBayes le asignó `GT=0/1`, pero con muy poca evidencia, y el `QUAL` del sitio es 0,0007. En Pool-seq, la "frecuencia" en ese pool sería 1/4 = 0,25, pero con 4 lecturas esa estimación no vale nada. Este sitio no sobrevive al filtrado.

<details>
<summary><strong>¿Cómo leer los Genotype Likelihoods (GL)?</strong></summary>

Para cada muestra, `GL` entrega tres números: la verosimilitud de los genotipos `0/0`, `0/1` y `1/1`, es decir, qué tan probable es observar estas lecturas **si** el genotipo fuera cada uno de ellos. Están en escala **log10** y normalizados para que el genotipo más verosímil tenga 0:

- Una diferencia de **1** entre dos valores significa que un genotipo es **10 veces** más verosímil que el otro; una diferencia de 2, 100 veces, y así sucesivamente.
- `SRR10260016`: `0, −1,20, −10,08` → `0/0` es el más verosímil; `0/1` es 10^1,2 ≈ 16 veces menos verosímil, y `1/1` es prácticamente imposible. Con 4 lecturas, todas `A`, es razonable, pero no es una certeza absoluta.
- `SRR10260022`: `0, −0,60, −5,02` → con solo 2 lecturas, `0/0` es apenas 10^0,6 ≈ 4 veces más verosímil que `0/1`. **Menos lecturas = menos diferencia entre genotipos = más incertidumbre.**
- `SRR10260014`: `−0,09, 0, −6,32` → `0/1` gana, pero `0/0` es casi igual de verosímil (10^0,09 ≈ 1,2 veces). FreeBayes eligió `0/1`, pero en realidad no puede distinguir entre ambos.

Este es el problema que discutimos en la sección 1.1: un genotipo "duro" (`GT`) oculta la incertidumbre, mientras que los **GL** la conservan. Por eso, con baja profundidad, programas como ANGSD (Day02_04) trabajan directamente con las verosimilitudes en lugar de los genotipos.

</details>
