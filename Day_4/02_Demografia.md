# Inferencia Demográfica

En esta etapa del curso, nos enfocaremos en la historia temporal de las poblaciones. El objetivo de la inferencia demográfica es reconstruir los cambios en el Tamaño Efectivo Poblacional (**N<sub>e</sub>​**) a lo largo del tiempo, permitiéndonos identificar eventos históricos como cuellos de botella, expansiones poblacionales o declives causados por cambios ambientales o antrópicos.

Para obtener una visión robusta y contrastada, utilizaremos dos aproximaciones de naturaleza distinta:
1. [**Stairway Plot 2**](https://doi.org/10.1186/s13059-020-02196-9) (Basado en el SFS): Este método utiliza la *Site Frequency Spectrum* (SFS) o Espectro de Frecuencia de Sitios.
    - Naturaleza: Es un método no paramétrico que no requiere una secuencia de referencia de alta calidad, lo que lo hace ideal para datos de genómica de poblaciones de baja cobertura.
    - Fortaleza: Es particularmente potente para detectar cambios demográficos en el pasado profundo (hace miles o decenas de miles de años).
    - Entrada: Utilizaremos el archivo SFS generado previamente con ANGSD.

2. [**GONE**](https://doi.org/10.1093/molbev/msaa169) (Basado en Desequilibrio de Ligamiento): Este método estima el N<sub>e</sub>​ reciente utilizando el Desequilibrio de Ligamiento (Linkage Disequilibrium, LD).
    - Naturaleza: Se basa en cómo se rompen las combinaciones de alelos a través de las generaciones debido a la recombinación.
    - Fortaleza: Es extremadamente sensible y preciso para la historia reciente (desde hace unas pocas generaciones hasta hace unos pocos cientos de años). Es ideal para detectar impactos humanos recientes o cambios climáticos post-glaciares inmediatos.
    - Entrada: Utilizaremos archivos en formato PLINK (.ped/.map).

### 2. Eventos demográficos antiguos

Stairway Plot 2 es una herramienta de inferencia demográfica no paramétrica que nos permite estimar las variaciones del tamaño efectivo poblacional (N<sub>e</sub>) a lo largo del tiempo. A diferencia de otros métodos que asumen un modelo predefinido (como un cuello de botella específico), Stairway Plot "deja que los datos hablen", ajustando una serie de pasos (como una escalera) para representar la historia demográfica.

### 2.1 ¿Cómo funciona y qué información utiliza?

El "sustrato" de esta herramienta es el SFS (Site Frequency Spectrum). El SFS es un resumen de cómo se distribuyen las frecuencias de las variantes genéticas en nuestra muestra.
- La señal en los datos: Las variantes raras (presentes en un solo individuo) suelen ser recientes y nos informan sobre la historia más cercana, mientras que las variantes comunes son más antiguas. Stairway Plot analiza la forma del SFS para deducir si la población ha crecido (acumulando muchas variantes raras) o se ha contraído (perdiendo variantes raras por deriva).
- Resiliencia a la baja cobertura: Al basarse en el SFS calculado desde verosimilitudes de genotipos (como las que generamos en ANGSD), es una herramienta extremadamente robusta para datos lcWGS (~6x como los de nuestra mosca), donde el llamado de genotipos individuales sería poco confiable.
- Sin necesidad de Outgroup: Utilizaremos un Folded SFS (SFS plegado), lo que significa que no necesitamos saber cuál es el alelo ancestral para realizar la inferencia.

### 2.2 Preparación de los datos y el Blueprint

Para esta sesión, utilizaremos el SFS global calculado para el Cromosoma NC_134397.1 de *Haematobia irritans*. Para evaluar eventos demográficos en "toda la especie", analizaremos la información genómica de todos los individuos disponibles (3 localidades, 10 individuos por localidad). El SFS global fue construido usando ANGSD para el llamado de variantes sobre el primer cromosoma de *H. irritans*, para esto es necesario incluir el argumento `-doSaf 1` (*site allele frequency likelihood*) durante el variant calling. Y luego, estimando el (multi) SFS usando la opción `realSFS`.

Stairway Plot requiere un archivo de configuración llamado **blueprint** que contiene tanto los datos genéticos como los parámetros biológicos de la especie.

Parámetros biológicos clave: Para convertir los resultados de unidades genéticas a tiempo real y número de individuos, debemos definir:
- L (Longitud efectiva): El número total de sitios analizados (sitios polimórficos + monomórficos) **que pasaron los filtros** con los que se calculó el SFS. En nuestro blueprint usamos el largo total del cromosoma (281.474.430 pb), que es una simplificación (ver la nota más abajo).
- μ (Tasa de mutación): Usaremos 2,8 × 10⁻⁹ por sitio por generación, estimada en *Drosophila melanogaster* ([Keightley et al. 2014](https://doi.org/10.1534/genetics.113.158758)). No hay una tasa medida para *H. irritans*, así que usamos la de otro díptero como aproximación.
- Tiempo de generación: Para la mosca de los cuernos, estimamos ~12 generaciones por año (0,08 años/generación).

<details>
<summary><strong>Nota: ¿por qué importa tanto L? Y otras precauciones</strong></summary>

Stairway Plot estima θ = 4N<sub>e</sub>μ **por sitio**, dividiendo la variación observada por L. Si L incluye sitios que en realidad no se analizaron (por ejemplo, regiones sin cobertura o descartadas por los filtros), θ queda subestimado y, con él, N<sub>e</sub>. Lo correcto es usar el total de sitios del SFS, incluida la clase de sitios monomórficos que entrega `realSFS`. Usar el largo del cromosoma es una aproximación: los valores absolutos de N<sub>e</sub> deben leerse con cautela, aunque la **forma** de la curva (aumentos o caídas) es más robusta.

Lo mismo pasa con μ y el tiempo de generación: cambian la escala de los ejes (cuántos individuos, cuántos años), pero no la forma de la historia.

Otra precaución: este SFS "global" junta tres localidades. Aunque los análisis de flujo génico sugieren que están conectadas, cualquier grado de estructura deja huellas en el SFS que Stairway Plot puede confundir con cambios demográficos (por ejemplo, un exceso de variantes de frecuencia intermedia puede parecer un cuello de botella). Es un buen punto para discutir al interpretar la curva.

</details>

<details>
<summary><strong>Plan B: copiar los resultados de Stairway Plot 2 desde <code>student24</code></strong></summary>

Si el clúster está lento o se cayó, el programa no corre en su cuenta, el análisis tarda demasiado y lo cancelaron (`Ctrl + C` o `scancel`), o simplemente se atrasaron, no se preocupen: copien la corrida completa que dejamos preparada y sigan con la interpretación y las figuras.

```bash
mkdir -p /home/courses/${USER}/Day04
cp -r /home/courses/student24/Day04_Backup/StairwayPlot_OK /home/courses/${USER}/Day04/
ls /home/courses/${USER}/Day04/StairwayPlot_OK
```

El archivo clave es `hirritans-global_fold.final.summary`: contiene la mediana y los intervalos de confianza de N<sub>e</sub> a lo largo del tiempo.

Con esto pueden continuar directamente en la sección 2.5 (figura en R).

</details>

### 2.3 Ejecución de Stairway Plot 2

El flujo de trabajo consiste en tres pasos: generar los scripts de ejecución a partir del blueprint, correr las estimaciones (incluyendo bootstrapping para intervalos de confianza) y visualizar los resultados.

Los archivos de entrada están en la carpeta `StairwayPlot` que copiamos al comienzo del día (si no la copiaron, vean la sección 1.3 de la sesión de flujo génico):

```bash
cd /home/courses/${USER}/Day04/StairwayPlot
ls
cat hirritans_fold.blueprint
```

El programa Stairway Plot 2 (v2.1.3) está instalado en la cuenta `student24`; el blueprint ya apunta a él en la línea `stairway_plot_dir`, así que no necesitan copiarlo.

Para realizar el análisis, seguiremos estos pasos:

1. Si es que no están en un nodo de cómputo, tendrán que solicitar recursos a SLURM.
```bash
srun -p mi100 --reservation=mi100_genom -n 1 -c 2 --mem=4G --time=02:00:00 --pty bash
```

2. Preparación del entorno: Stairway Plot 2 es un programa escrito en Java, así que solo necesitamos cargar Java:
```bash
module purge
module load Java/17.0.4
```

Luego, mediante el siguiente comando, el programa automáticamente creará el script bash que será necesario para correr el análisis (`-cp` le indica a Java dónde está el programa):
```bash
cd /home/courses/${USER}/Day04/StairwayPlot
java -cp /home/courses/student24/software/stairway-plot-v2/stairway_plot_v2.1.3/stairway_plot_es Stairbuilder hirritans_fold.blueprint
```

Si revisamos nuevamente el contenido de la carpeta con `ls`, veremos que ahora tenemos un nuevo directorio llamado `hirritans-global_fold` donde se guardarán los resultados, y un objeto llamado `hirritans_fold.blueprint.sh` que ahora ejecutaremos para correr el análisis.

```bash
bash hirritans_fold.blueprint.sh
```

Stairway Plot realiza cientos de iteraciones (bootstraps) para calcular los intervalos de confianza. En el taller, utilizaremos 200 réplicas (`ninput: 200` en el blueprint) para asegurar que nuestra curva de N<sub>e</sub> sea estadísticamente sólida, aunque en un estudio real este valor podría ser mucho mayor.

Para entender qué está pasando en la "caja negra" de Stairway Plot 2, hay que entender que el programa no busca una única solución, sino que intenta encontrar un consenso mediante muchas piezas.
1. ¿Qué son las `nrand`?: se refiere a los puntos de ruptura (break points) o "escalones" que el programa puede usar para modelar la historia.
- Por qué son 4 valores: En el blueprint pusimos nrand: 7 15 22 28. Esto significa que Stairway Plot realizará el análisis cuatro veces por separado (o en cuatro conjuntos de hilos).
    - Primero intentará ajustar la historia usando solo 7 escalones (un modelo simple).
    - Luego con 15, luego con 22 y finalmente con 28 escalones (un modelo muy complejo).
    - La lógica: Al final, el programa promedia los resultados de estas 4 configuraciones. Esto evita el sobreajuste (overfitting): si solo usáramos 28, la curva sería demasiado ruidosa; si solo dejamos en 7, sería demasiado plana. Al usar varios valores, el resultado final es una curva suavizada y más realista.

2. ¿Qué es el proceso `addTheta`?: 
- En genética de poblaciones, θ (Theta) se define como θ=4Ne​μ.
    - Como la tasa de mutación (μ) suele ser constante, θ es un reflejo directo del tamaño efectivo (Ne​).
    - El paso addTheta: Es cuando el programa toma una de las sub-estimaciones (ya sea de un bootstrap o de una configuración `nrand`) y calcula el valor de Ne​ para un punto específico en el tiempo.
    - Básicamente, "añadir un Theta" es como poner un ladrillo en la construcción de la escalera demográfica.

### 2.4 Ejecución y Gestión de Tiempos

Debido a que Stairway Plot 2 realiza cientos de evaluaciones de máxima verosimilitud (combinando los bootstraps con las diferentes configuraciones de `nrand`), el análisis completo es computacionalmente intensivo y puede tardar varias horas en completarse, dependiendo de la carga del clúster.

En un escenario real, dejaríamos que el trabajo terminara en el clúster. Sin embargo, para fines de este taller, lanzamos el proceso para entender la mecánica y luego lo cancelaremos para trabajar con resultados pre-calculados.

Para detener el proceso, presionen `Ctrl + C` en la terminal donde se está ejecutando. Si el `srun` quedó abierto en otra terminal, pueden identificar su Job ID y cancelarlo:

```bash
squeue -a --me

# Luego, pueden cancelar el trabajo usando
scancel JOBID
```

En un análisis real, en lugar de correrlo en un `srun`, lo enviaríamos como trabajo con `sbatch`. En la carpeta está el script `stairway_hi.sbatch`, que hace los dos pasos anteriores (`Stairbuilder` y el `.sh`); se lanza desde el nodo login con `sbatch stairway_hi.sbatch`.

Para poder proceder con la interpretación biológica, copiaremos una corrida completa que hemos preparado previamente:

```bash
cp -r /home/courses/student24/Day04_Backup/StairwayPlot_OK /home/courses/${USER}/Day04/
ls /home/courses/${USER}/Day04/StairwayPlot_OK
```

### 2.5 Visualización de la "Escalera" en R

Una vez terminada la fase de cómputo en el clúster, el archivo más importante es el que tiene la extensión `.final.summary`. Este archivo contiene la mediana y los intervalos de confianza del N<sub>e</sub> escalados por el tiempo.

Generaremos el gráfico **en el clúster**, con un ambiente de R que dejamos instalado en la cuenta `student24`. Dentro de un nodo de cómputo:

```bash
module purge
module load miniconda3/24.7.1-zen4-5
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /home/courses/student24/.conda/envs/rplots
```

```bash
cd /home/courses/${USER}/Day04/StairwayPlot_OK
cp /home/courses/${USER}/Day04/StairwayPlot/Graph_StairwayPlot.R .
Rscript Graph_StairwayPlot.R
```

El script lee el archivo de resumen y transforma los resultados en una curva demográfica: en el eje X, los años antes del presente, y en el eje Y, el tamaño efectivo poblacional (N<sub>e</sub>), ambos en escala logarítmica, con la mediana (línea negra) y el intervalo de confianza del 95 % (banda celeste). La figura queda en `stairway_hirritans.png`: descárguenla a su computador y ábranla.

**Nota Técnica:** la conversión a años y a número de individuos la hace Stairway Plot (no el script de R), usando la tasa de mutación (μ) y el tiempo de generación que definimos en el blueprint.

**¿Qué muestra nuestra curva?** Un N<sub>e</sub> de ~300.000 hace unos miles de años que **decrece de forma continua** hasta valores de apenas ~5 en el presente. ¿Es creíble que la mosca de los cuernos, una plaga abundante del ganado, tenga hoy un N<sub>e</sub> de 5? No. Antes de interpretarlo como un colapso real, revisemos el SFS del blueprint:

```bash
grep "^SFS" /home/courses/${USER}/Day04/StairwayPlot/hirritans_fold.blueprint
```

La primera clase (*singletons*, variantes vistas en una sola copia) tiene **9.720** sitios, mientras que la segunda (*doubletons*) tiene **103.533**. En una población real, los singletons suelen ser la clase **más** abundante del SFS. Este déficit enorme es un artefacto típico de la secuenciación de baja cobertura: una variante presente en un solo cromosoma de un solo individuo, leída con 1–2 lecturas, es muy difícil de distinguir de un error de secuenciación, y los filtros la eliminan. Como las variantes raras son las que informan sobre el pasado **reciente**, su ausencia se traduce en un N<sub>e</sub> reciente artificialmente pequeño.

Otros factores se suman: el SFS reúne tres localidades (sección 2.2), y las estimaciones de menos de ~1 año (~12 generaciones, zona gris del gráfico) no son confiables.

**Además, Stairway Plot no es el método ideal para una especie invasora.** El SFS acumula la historia de muchísimas generaciones: la mayor parte de la variación que vemos hoy en Chile se originó mucho antes de la invasión, en el rango nativo (Europa) y durante la expansión de la especie por América. Una reconstrucción que llega a miles de años atrás está **mezclando procesos muy distintos**: lo que ocurrió en el rango invadido en las últimas décadas (la introducción en 1993, el cuello de botella de los fundadores y la expansión posterior) con las huellas de lo que pasó hace miles de generaciones en el rango nativo. Además, el modelo asume una población única que cambia de tamaño en el tiempo, sin introducciones ni mezcla entre fuentes. Por eso, para una historia reciente como esta, métodos basados en desequilibrio de ligamiento como GONE (sección 3) son más informativos, y la curva de Stairway Plot debe leerse como un ejemplo de los límites del método más que como la historia de las poblaciones chilenas.

**Para discutir:** el blueprint tiene una opción comentada, `smallest_size_of_SFS_bin_used_for_estimation`. Si se cambia a `2`, Stairway Plot ignora los singletons. ¿Qué esperarían que pase con la parte reciente de la curva? ¿Qué partes de la historia (la antigua o la reciente) les parecen más confiables?

<details>
<summary><strong>Alternativa: graficar en su propio computador</strong></summary>

Descarguen la carpeta `StairwayPlot_OK` (basta con el archivo `.final.summary`) y el script `Graph_StairwayPlot.R` del GitHub del curso. Ábranlo en RStudio, fijen esa carpeta como directorio de trabajo y ejecútenlo. Si les faltan paquetes, quiten el comentario `#` de la línea `install.packages(...)`.

</details>


### 3. Eventos demográficos recientes

Para que GONE pueda estimar el Desequilibrio de Ligamiento (LD), no basta con conocer las frecuencias alélicas globales; necesitamos conocer la configuración de alelos en cada individuo (genotipos).

Aunque trabajamos con datos de baja cobertura (lcWGS), utilizamos ANGSD para realizar un "llamado de genotipos" basado en un enfoque bayesiano. A continuación, explicamos los parámetros críticos que nos permitieron pasar de probabilidades a los archivos que GONE puede leer:

### 3.1 Parámetros de Generación de Genotipos en ANGSD

1. `-doPost 1`: Este parámetro indica a ANGSD que calcule la Probabilidad Posterior de cada genotipo posible (homocigoto dominante, heterocigoto, homocigoto recesivo).
    - ¿Por qué es importante? En lugar de adivinar el genotipo basándose solo en las lecturas (que en lcWGS son pocas), este comando usa las frecuencias alélicas de la población como "información previa" (prior) para asignar una probabilidad más robusta a cada genotipo mediante el teorema de Bayes.

2. `-doGeno 4`: Este comando le pide a ANGSD que escriba o "llame" los genotipos basándose en las probabilidades calculadas anteriormente.
    - El valor 4: Indica el formato de salida. Específicamente, genera un archivo donde los genotipos se representan en un formato compatible con PLINK que tendremos que usar más adelante.

3. `-doBcf 1`: Este parámetro ordena la creación de un archivo en formato VCF (Variant Call Format).
    - Utilidad: Este archivo VCF es el puente que nos permite usar herramientas externas como bcftools para filtrar o PLINK para convertir los datos al formato final de GONE.

### 3.2 Filtros y formato

Dado que el genoma de *Haematobia* es extenso y el análisis de Desequilibrio de Ligamiento (LD) es computacionalmente demandante, realizamos un paso de submuestreo y conversión de formatos para asegurar que el ejercicio sea fluido.

1. Filtrado de Variantes con bcftools: En lugar de procesar millones de SNPs, seleccionamos únicamente los primeros 15,000 sitios del archivo VCF original.
    - Utilizamos bcftools por su eficiencia para manejar archivos comprimidos:
        - ¿Por qué 15,000?: Este volumen de datos es suficiente para capturar la señal demográfica del cromosoma seleccionado sin saturar la memoria RAM de los equipos, permitiendo que el software GONE termine el análisis en pocos minutos.
        - Integridad de datos: Al extraer el bloque inicial (incluyendo el header), mantenemos la relación espacial de los SNPs, lo cual es fundamental para calcular el LD decaído en función de la distancia.

2. Conversión a Formato PLINK con PLINK2: El software GONE no lee archivos VCF directamente; requiere el formato clásico de PLINK (archivos .ped y .map). Para esta transformación utilizamos PLINK2:
    - Archivo `.map` (Mapa genético): Contiene la información de las variantes (cromosoma, ID del SNP y posición física en pares de bases). Es el archivo que le dice a GONE "dónde" está cada marcador.
    - Archivo `.ped`: Contiene la información de los individuos y sus respectivos genotipos para cada uno de los 15,000 SNPs.

3. Normalización Final: Para garantizar la compatibilidad total con los binarios de GONE (programados en Fortran/C++), aplicamos un script de limpieza para:
    - Renombrar los cromosomas a valores numéricos simples.
    - Renombrar los SNPs a un formato correlativo (SNP1, SNP2, ...).
    - Asegurar que los nombres de los individuos no contengan rutas de archivos o caracteres especiales.

<details>
<summary><strong>Precaución: ¿qué individuos hay en <code>popA</code>?</strong></summary>

Revisemos qué individuos tiene el archivo de entrada:

```bash
cut -d " " -f2 /home/courses/${USER}/Day04/GONE/popA.ped | cut -c1-4 | sort | uniq -c
```

```
     10 HIAC
     10 HILC
     10 HIMS
```

`popA` contiene las **tres localidades juntas** (Quellón, Quillota y Talca). GONE asume que los individuos pertenecen a **una sola población panmíctica**. Si las localidades estuvieran fuertemente diferenciadas, mezclarlas generaría desequilibrio de ligamiento que no se debe a la deriva sino a la estructura (el **efecto Wahlund** aplicado al LD), y GONE podría interpretarlo como un N<sub>e</sub> más pequeño, sobre todo en las generaciones más recientes.

En nuestro caso, los análisis de la sesión de flujo génico sugieren que las localidades están conectadas (diferenciación que se explica por la distancia y sin barreras claras), por lo que tratarlas como una sola población es un supuesto razonable como primera aproximación. Aun así, conviene interpretar con cautela las generaciones más recientes.

Además, usamos los **primeros 15.000 SNPs contiguos** del cromosoma. GONE obtiene la información del N<sub>e</sub> reciente de pares de loci poco ligados (lejanos entre sí); con un bloque contiguo hay menos pares lejanos y la estimación pierde precisión.

Para un análisis más robusto, habría que:
1. Comparar con análisis **por localidad** (con más individuos: ~10 por población es poco).
2. Usar SNPs repartidos en todo el genoma.
3. Considerar GONE2 / currentNe2 (Santiago, Köpke y Caballero 2025, *Nature Communications* 16: 6054), una versión nueva que tolera mejor la baja cobertura, los errores de genotipado y la estructura poblacional.

</details>

<details>
<summary><strong>Plan B: copiar los resultados de GONE desde <code>student24</code></strong></summary>

Si el clúster está lento o se cayó, el programa no corre en su cuenta, el análisis tarda demasiado y lo cancelaron (`Ctrl + C` o `scancel`), o simplemente se atrasaron, no se preocupen: copien la corrida completa que dejamos preparada y sigan con la interpretación y las figuras.

```bash
mkdir -p /home/courses/${USER}/Day04
cp -r /home/courses/student24/Day04_Backup/GONE_OK /home/courses/${USER}/Day04/
ls /home/courses/${USER}/Day04/GONE_OK
```

El archivo clave es `Output_Ne_popA`: la media geométrica de N<sub>e</sub> de las 40 réplicas para cada generación hacia el pasado. Es la misma corrida que ustedes harían con `script_GONE.sh popA`, con los mismos datos y parámetros.

Con esto pueden continuar directamente en la sección 3.4 (revisión de resultados y figura en R).

</details>

### 3.3 Ejecución de GONE y Análisis Demográfico

GONE es un software potente para estimar la historia del tamaño efectivo poblacional (N<sub>e</sub>) a partir de datos de Desequilibrio de Ligamiento (LD). El análisis es "simple" y se ejecuta usando un script que se descarga del [GitHub](https://github.com/esrud/GONE?tab=readme-ov-file) del equipo desarrollador del algoritmo.

1. Configuración de Parámetros: El comportamiento de GONE se controla a través del archivo `INPUT_PARAMETERS_FILE`. Para este ejercicio, utilizaremos los valores por defecto (fase desconocida, `PHASE=2`; tasa de recombinación de 1 cM/Mb, `cMMb=1`; 40 réplicas, `REPS=40`), con **una excepción importante**: el número de hilos.

```bash
cd /home/courses/${USER}/Day04/GONE
grep -E "^(PHASE|cMMb|REPS|threads)" INPUT_PARAMETERS_FILE
```

Por defecto, GONE trae `threads=-99`, que significa "usar **todos** los procesadores de la máquina". En nuestro nodo eso son 128 cores, que comparten todas las personas del curso. Por eso lo dejamos en `threads=2`, igual que los cores que pedimos con `srun` (también ajustamos `script_GONE.sh` para que la última fase respete ese valor). Siempre revisen este tipo de opciones antes de correr un programa en un clúster compartido.

2. Permisos de Ejecución (`chmod`): Antes de correr el software, debemos asegurarnos de que el sistema operativo del clúster tenga permiso para ejecutar los scripts y los binarios. Para ello usamos el comando `chmod` (abreviatura de Change Mode), que se utiliza para cambiar los permisos de acceso de archivos y directorios. En la instrucción que usaremos, el flag `+x` otorga permisos de ejecución, permitiendo que los scripts se activen como programas.

```bash
# Dar permiso al script principal
chmod +x script_GONE.sh

# Dar permiso a todos los binarios internos necesarios
chmod +x PROGRAMMES/*
```
Como el cálculo de LD es intensivo, no debemos ejecutarlo en el nodo de acceso (login node). Pediremos una sesión interactiva en un nodo de cómputo con el  comando que hemos usado durante el curso:

```bash
srun -p mi100 --reservation=mi100_genom -n 1 -c 2 --mem=8G --time=02:00:00 --pty bash
```

Una vez dentro del nodo, nos cambiamos al directorio de trabajo y ejecutamos el análisis (con 2 cores tarda unos **8 minutos**):

```bash
cd /home/courses/${USER}/Day04/GONE

bash script_GONE.sh popA
```

Desglose del comando:
- `bash`: El intérprete que ejecuta el script.
- `script_GONE.sh`: El script principal que coordina todas las fases del análisis (división por cromosomas, cálculo de LD y estimación de N<sub>e</sub>).
- `popA`: Es el prefijo de los archivos de entrada. El script buscará automáticamente los archivos `popA.map` y `popA.ped`.

### 3.4 Revisión de Resultados

Al terminar, el resultado principal es el archivo `Output_Ne_popA`, con la media geométrica de N<sub>e</sub> de las 40 réplicas para cada generación hacia el pasado:

```bash
head -5 Output_Ne_popA
```

```
Ne averages over 40 independent estimates.
Generation      Geometric_mean
1       115.984
2       115.984
3       115.984
```

(Sus valores pueden variar levemente: GONE usa réplicas aleatorias. En dos corridas nuestras obtuvimos ~115,1 y ~116,0.)

Las primeras generaciones suelen ser las más ruidosas en GONE; veremos la curva completa en el gráfico.

Si el clúster presenta alta demanda o el análisis demora más de lo previsto, hemos preparado una corrida previa. Si es necesario, detengan el análisis con `Ctrl + C` y copien los resultados a su directorio personal para continuar con el taller:

```bash
cp -r /home/courses/student24/Day04_Backup/GONE_OK /home/courses/${USER}/Day04/
```

Para visualizar la curva de N<sub>e</sub>, usaremos el mismo ambiente de R compartido. Dentro de un nodo de cómputo, en la carpeta donde está `Output_Ne_popA` (la suya, `GONE`, o la de respaldo, `GONE_OK`):

```bash
module purge
module load miniconda3/24.7.1-zen4-5
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /home/courses/student24/.conda/envs/rplots
```

```bash
cd /home/courses/${USER}/Day04/GONE
Rscript /home/courses/${USER}/Day04/GONE/Graph_GONE.R
```

(Si usan la corrida de respaldo, cambien el `cd` por `cd /home/courses/${USER}/Day04/GONE_OK`.)

La figura queda en `gone_popA.png`: descárguenla a su computador y ábranla. Verán la curva de N<sub>e</sub> desde la generación más reciente (izquierda) hacia el pasado (derecha), con una zona naranja que marca el ingreso de la especie a Chile.

**¿Qué muestra nuestra curva?** Leída desde el pasado hacia el presente (de derecha a izquierda):
1. Un N<sub>e</sub> relativamente estable, de ~9.000, hace más de ~580 generaciones.
2. Una **caída fuerte**, hasta un mínimo de ~40, entre ~430 y ~500 generaciones atrás.
3. Una **expansión** sostenida que lleva el N<sub>e</sub> a cientos de miles en las últimas ~200 generaciones.
4. Un valor bajo (~115) en las primeras ~5 generaciones, que debe tomarse con cautela: es la zona más ruidosa del método.

El cuello de botella seguido de expansión coincide con el **ingreso de *H. irritans* a Chile** (ver el desplegable siguiente): es la firma esperada de un evento de fundación, en el que pocos individuos colonizan un territorio nuevo y luego la población crece.

<details>
<summary><strong>La invasión de <i>Haematobia irritans</i> en Chile y su huella en GONE</strong></summary>

La mosca de los cuernos es nativa de Europa y fue introducida en América en el siglo XIX (primero en Norteamérica). Desde ahí se expandió hacia el sur del continente, y su presencia en Chile fue **reportada por primera vez en 1993**.

Para comparar este dato con GONE hay que convertir generaciones en años. *H. irritans* tiene un ciclo de vida muy corto (de huevo a adulto en un par de semanas en condiciones favorables) y se estiman **entre 10 y 15 generaciones por año**. Nuestras muestras son de 2024–2025, así que 1993 corresponde a unos 32 años atrás:

| Generaciones por año | Generaciones desde 1993 |
|---|---|
| 10 | ~320 |
| 12 | ~385 |
| 15 | ~480 |

El mínimo de N<sub>e</sub> que estima GONE (~430–500 generaciones atrás) cae dentro o muy cerca de ese rango. Es decir, el análisis recupera, solo a partir del desequilibrio de ligamiento en el genoma de 30 moscas, un evento histórico documentado: la llegada de unos pocos fundadores y la posterior expansión de la población en el país.

Algunas precauciones al interpretarlo:
- La conversión depende del tiempo generacional, que varía con el clima (más generaciones por año en el norte que en el sur).
- El N<sub>e</sub> durante el cuello de botella (~40) es una estimación con mucha incertidumbre; lo robusto es el **patrón** (caída y expansión), más que el número exacto.
- El N<sub>e</sub> "antes" de la invasión refleja a la población de origen, no a una población chilena.

</details>

<details>
<summary><strong>Alternativa: graficar en su propio computador</strong></summary>

Descarguen la carpeta `GONE_OK` (o su carpeta `GONE`) y el script `Graph_GONE.R` del GitHub del curso. Ábranlo en RStudio, fijen esa carpeta como directorio de trabajo (Session > Set Working Directory) y ejecútenlo. Si les faltan paquetes, quiten el comentario `#` de la línea `install.packages(...)`.

</details>

- Para discutir:
    - ¿En qué momento ocurre el cuello de botella? ¿Cómo cambiaría esa fecha si la especie tuviera 10 o 15 generaciones por año?
    - ¿Qué parte de la curva les parece más confiable y cuál menos? ¿Podría la mezcla de localidades influir en las generaciones más recientes?
    - ¿Coincide la historia reciente (GONE) con la historia antigua (Stairway Plot)? Recuerden que cada método mira una escala de tiempo distinta y que ambos analizaron las tres localidades juntas.
    - Si tuvieran que repetir el análisis, ¿cómo armarían los datos de entrada?
