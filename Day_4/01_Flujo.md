# Flujo Genético y Conectividad Poblacional

El flujo genético es la fuerza microevolutiva que mantiene la cohesión entre las poblaciones. A diferencia de la deriva genética, que promueve la divergencia, el intercambio de alelos entre poblaciones tiende a homogeneizar las frecuencias alélicas y a aumentar la diversidad genética local.

En este taller, pasaremos de la teoría de los modelos a la práctica con datos genómicos reales, explorando cómo el movimiento de individuos (o gametos) moldea la arquitectura genética de las poblaciones de estudio.

### 1.1 De la Teoría a los Datos Genómicos

En las sesiones teóricas previas, discutimos modelos clásicos como el modelo de islas de Wright y el modelo de *stepping-stone*. Vimos que, bajo ciertas condiciones, podemos estimar el número de migrantes por generación (**N<sub>e</sub>​M**) a partir del estadístico <b>F<sub>ST</sub></b>​. Sin embargo, en la era de la genómica, tenemos la oportunidad de ir más allá de estas simplificaciones:

- Más allá del equilibrio: Los modelos clásicos suelen asumir un equilibrio entre migración y deriva. Con las herramientas actuales, podemos detectar eventos de flujo genético recientes vs. históricos.
- Direccionalidad: No solo nos interesa saber cuánto flujo hay, sino hacia dónde va (fuentes y sumideros).
- El paisaje como barrera: El flujo genético no ocurre en el vacío; está limitado por la geografía, el ambiente y la ecología de la especie.

### 1.2 Una Aproximación Multi-Herramienta

En bioinformática, no existe una herramienta que sea útil en todos los escenarios para inferir el flujo genético. Cada software utiliza diferentes algoritmos y "sustratos" de información (algunos usan frecuencias alélicas, otros genotipos individuales o matrices de disimilitud).

Para este taller, hemos diseñado un flujo de trabajo que integra dos aproximaciones complementarias. El objetivo es que aprendan a contrastar resultados: cuando diferentes métodos con distintas naturalezas de datos coinciden, nuestra hipótesis biológica se robustece.

### 1.3 Preparación: datos y recursos

Primero copiemos a nuestra cuenta los datos y scripts que usaremos durante esta sesión, y creemos la carpeta donde SLURM guardará los registros (*logs*) de los trabajos:

```bash
cp -r /home/courses/student24/Day04 /home/courses/${USER}/
mkdir -p /home/courses/${USER}/Day04/LOGS
ls /home/courses/${USER}/Day04
```

Deberían ver cuatro carpetas: `BA3`, `EEMS`, `GONE` y `StairwayPlot` (las dos últimas las usaremos en la sesión de demografía).

**No instalaremos ningún programa.** BayesAss, EEMS, GONE y Stairway Plot ya están instalados en la cuenta `student24` (en `/home/courses/student24/software/`) y los scripts los llaman por su ruta completa. Así evitamos que todo el curso compile o instale lo mismo a la vez, lo que sobrecarga el clúster.

<details>
<summary><strong>Plan B: copiar TODOS los resultados del día desde <code>student24</code></strong></summary>

Si en algún momento algo falla (el clúster está lento o se cae, un programa no corre en su cuenta, o tuvieron que cancelar un análisis), pueden copiar de una vez todas las corridas completas del día y seguir con la interpretación y las figuras:

```bash
mkdir -p /home/courses/${USER}/Day04
cp -r /home/courses/student24/Day04_Backup/* /home/courses/${USER}/Day04/
ls /home/courses/${USER}/Day04
```

Quedarán las carpetas `BA3_OK`, `EEMS_OK`, `StairwayPlot_OK` y `GONE_OK`, con los resultados de cada análisis. En cada sección también hay un desplegable como este, para copiar solo los resultados de ese análisis.

</details>

<details>
<summary><strong>Cómo se instaló el software (referencia, no lo ejecuten durante el curso)</strong></summary>

EEMS y BA3-SNPs no tienen paquetes listos para instalar, así que se compilaron desde su código fuente. Para no depender de los módulos del clúster, se creó un ambiente conda con un compilador moderno y las librerías que necesitan:

```bash
conda create -n day04 -c conda-forge -c bioconda \
  cxx-compiler make git unzip gsl "libboost-devel=1.84" "eigen=3.4" "openjdk=17" plink2
```

Luego, con ese ambiente activo:
- **EEMS** (`runeems_snps`): se clonó [su repositorio](https://github.com/dipetkov/eems) y se compiló con `make linux`, indicando dónde están Boost y Eigen dentro del ambiente.
- **BA3-SNPs**: se clonó [su repositorio](https://github.com/stevemussmann/BayesAss3-SNPs) y se compiló con `make` (usa las librerías GSL y Boost).
- **Stairway Plot 2**: es un programa en Java; solo hay que descomprimirlo.
- **GONE**: trae sus binarios para Linux ya compilados.

Los binarios quedaron "amarrados" a las librerías del ambiente (con `rpath`), por lo que funcionan sin cargar módulos ni activar el ambiente.

</details>

### 2. BayesAss (BA3): Estimando Migración Reciente

[BayesAss](https://doi.org/10.1093/genetics/163.3.1177), específicamente la versión [BA3-SNPs]( https://doi.org/10.1111/2041-210X.13252), es uno de los programas más utilizados para estimar tasas de migración contemporánea. A diferencia de los métodos basados en <b>F<sub>ST</sub></b>, que asumen un equilibrio de largo plazo entre migración y deriva, BayesAss nos da una "fotografía" de lo que ha ocurrido en las últimas 2 a 3 generaciones.

#### 2.1 ¿Cómo funciona y qué información utiliza?

El "sustrato" de BayesAss son los genotipos individuales multilocus. El programa utiliza un algoritmo de Cadenas de Markov Monte Carlo (MCMC) para estimar la probabilidad de que un individuo sea un migrante de primera o segunda generación.

- Identificación de "Extranjeros": BA3 busca combinaciones de alelos que son comunes en una población pero raras en la población donde el individuo fue muestreado. Si un individuo tiene un genotipo que es mucho más probable en la Población B que en la Población A (donde se colectó), el modelo lo identifica como un posible migrante.

- Supuestos clave:
    - Desequilibrio de ligamiento (LD): Asume que los loci son independientes.
    - Frecuencias alélicas: Requiere que las poblaciones tengan ciertas diferencias en sus frecuencias para poder asignar el origen de los individuos.
    - Muestreo: Los resultados son más robustos cuando se han muestreado todas las poblaciones que intercambian migrantes (sistema cerrado).
    - Migración baja: el modelo asume que la proporción de migrantes por generación es pequeña (la proporción de no migrantes en cada población está restringida a valores ≥ 2/3).

**Nota Teórica**: A diferencia de muchos métodos de asignación, BayesAss no asume equilibrio de Hardy-Weinberg. Esto lo hace ideal para sistemas reales donde puede haber endogamia o donde el flujo genético reciente ha perturbado las proporciones genotípicas. Lo que sí hace es utilizar la información de los genotipos para estimar simultáneamente las tasas de migración y los coeficientes de inbreeding (F).

#### 2.2 Preparación de los datos

BayesAss fue diseñado originalmente para microsatélites o SNPs de representación reducida (RADseq/GBS). Entonces, para este taller, realizamos un procesamiento especial de los datos de *Haematobia irritans*:

- De Probabilidades a Genotipos Duros: BA3 no puede leer archivos BEAGLE o verosimilitudes de ANGSD directamente; requiere genotipos definidos (0/0, 0/1, 1/1). Por ello, en ANGSD utilizamos:
    - `-doPost 2`: Para calcular las probabilidades posteriores de los genotipos usando un prior uniforme.
    - `-doGeno 3`: Para realizar el "Hard Calling" y obtener el genotipo más probable para cada individuo.

- Simulando RADseq (Filtros Estrictos): Para evitar el ruido inherente a la baja cobertura y cumplir con el supuesto de independencia, aplicamos una estrategia de "submuestreo y limpieza":
    - Filtros de Calidad: Solo conservamos sitios con alta probabilidad de ser SNPs verdaderos y alta cobertura.
    - Pruning por cercanía: En lugar de usar todo el primer cromosoma, seleccionamos SNPs espaciados (cada ~50 kb) para minimizar el ligamiento (LD).

- Resultado: Terminamos con un set de **4.126 loci**, que representan ventanas de información a lo largo del cromosoma, simulando la estructura de un set de datos de representación reducida.

Revisemos el archivo de entrada:

```bash
cd /home/courses/${USER}/Day04/BA3
head -3 hi_chr1_demo.immanc
```

```
HIAC2401.chr1.ds0.25	pop_1	chrNC_134397.1_49209_G/C	01	01
HIAC2401.chr1.ds0.25	pop_1	chrNC_134397.1_149463_A/G	01	01
HIAC2401.chr1.ds0.25	pop_1	chrNC_134397.1_199822_G/A	01	02
```

Es el formato *immanc* que pide BA3-SNPs: una línea por individuo y locus, con las columnas **individuo, población, locus, alelo 1 y alelo 2**. Los alelos se codifican como `01` y `02`, y **`00` es un dato faltante**. Las poblaciones son `pop_1` = Quellón (individuos HIAC), `pop_2` = Quillota (HILC) y `pop_3` = Talca (HIMS).

```bash
# ¿Cuántos loci distintos hay? (debe coincidir con NLOCI del script)
cut -f3 hi_chr1_demo.immanc | sort -u | wc -l

# ¿Qué proporción de los alelos son datos faltantes?
cut -f4,5 hi_chr1_demo.immanc | tr '\t' '\n' | sort | uniq -c
```

Cerca del 29 % de los genotipos son faltantes: es el costo de pasar de verosimilitudes a genotipos duros con datos de baja cobertura. Ningún locus está completamente vacío, lo que es importante: BA3-SNPs falla si un locus no tiene ningún dato.

<details>
<summary><strong>Plan B: copiar los resultados de BayesAss (BA3) desde <code>student24</code></strong></summary>

Si el clúster está lento o se cayó, el programa no corre en su cuenta, el análisis tarda demasiado y lo cancelaron (`Ctrl + C` o `scancel`), o simplemente se atrasaron, no se preocupen: copien la corrida completa que dejamos preparada y sigan con la interpretación y las figuras.

```bash
mkdir -p /home/courses/${USER}/Day04
cp -r /home/courses/student24/Day04_Backup/BA3_OK /home/courses/${USER}/Day04/
ls /home/courses/${USER}/Day04/BA3_OK
```

La carpeta contiene la matriz de migración (`hi_chr1_BA3.txt`), la traza de la cadena MCMC (`hi_chr1_demo.trace.txt`) y los archivos de entrada y el script que usamos.

Con esto pueden continuar directamente en la sección 2.4 (interpretación de la matriz) y 2.5 (figura en R).

</details>

#### 2.3 Ejecución de BayesAss

El script de BayesAss requiere que definamos la duración de la cadena MCMC y los parámetros de "salto" (mixing parameters) para las frecuencias alélicas (a), las tasas de migración (m) y el coeficiente de inbreeding (f). A continuación explicamos la sección de parámetros del script `ba3_hi.sbatch` que se encuentra en el directorio `BA3`.

```bash
# ---- Rutas ----
BA3="/home/courses/student24/software/BayesAss3-SNPs/BA3-SNPS"   # binario compartido
INPUT="hi_chr1_demo.immanc"
OUT="hi_chr1_BA3.txt"

# ---- Parámetros ----
NLOCI=4126
ITER=1000000
BURN=100000
SAMP=1000
SEED=12345

DELTA_M=0.35
DELTA_A=0.85
DELTA_F=0.04

# ---- Ejecutar BayesAss ----
"${BA3}" \
  -F "${INPUT}" \
  -l "${NLOCI}" \
  -i "${ITER}" \
  -b "${BURN}" \
  -n "${SAMP}" \
  -m "${DELTA_M}" \
  -a "${DELTA_A}" \
  -f "${DELTA_F}" \
  -s "${SEED}" \
  -v \
  -t \
  -o "${OUT}"
```

Para que BayesAss estime correctamente las tasas de migración, no basta con darle los datos; debemos configurar el algoritmo de Cadenas de Markov Monte Carlo (MCMC). A continuación, explicamos qué hace cada parámetro en nuestro script sbatch:

1. Datos de entrada
- `-F ${INPUT}`: el archivo en formato *immanc*.
- `-l ${NLOCI}` (4.126): el número de loci del archivo. **Debe coincidir exactamente** con el número de loci distintos que contamos arriba.

2. Configuración de la Cadena (MCMC)
- `-i ${ITER}` (1.000.000): Es el número total de iteraciones. El programa explorará el espacio de probabilidades buscando la mejor solución.
- `-b ${BURN}` (100.000): El Burn-in o período de calentamiento. Descartamos las primeras 100.000 iteraciones porque al principio el algoritmo está "adivinando" y sus resultados no son confiables.
- `-n ${SAMP}` (1.000): El intervalo de muestreo (thinning). Para evitar que los datos estén autocorrelacionados, solo guardamos el resultado de cada 1.000 pasos.
- `-s ${SEED}` (12345): La semilla aleatoria. Es vital para la reproducibilidad. Si usas la misma semilla y los mismos datos, obtendrás exactamente el mismo resultado.

3. Los Parámetros de Salto (Delta Δ): Estos son los parámetros más técnicos y críticos de BA3. Controlan el tamaño del "paso" que da el algoritmo en cada iteración:
- `-m DELTA_M` (0.35 - Tasas de migración): Controla cuánto cambian las tasas de migración propuestas en cada paso.
- `-a DELTA_A` (0.85 - Frecuencias alélicas): Controla la variación en las propuestas de frecuencias de alelos.
- `-f DELTA_F` (0.04 - Coeficiente de inbreeding): Controla los cambios en la estimación de la endogamia.

¿Cómo saber si estos valores son correctos? La regla de oro en BayesAss es que las tasas de aceptación (que veremos en el archivo de log) deben estar entre el 20% y el 60%.
- Si la aceptación es muy alta (ej. 90%), los pasos son muy cortos y el programa no explora bien el espacio.
- Si es muy baja (ej. 5%), los saltos son demasiado grandes y el algoritmo "se cae" constantemente.

4. Flags Adicionales
- `-v`: Activa el modo verbose para que podamos ver el progreso y las tasas de aceptación en el archivo de log.
- `-t`: Guarda la traza (*trace*) del log-likelihood en cada muestra, que nos permite revisar si la cadena convergió.
- `-o ${OUT}`: el archivo donde se escribirá el resultado final (la matriz de migración).

<details>
<summary><strong>¿Cuántas iteraciones, cuánto burn-in y cada cuánto muestrear? Convergencia en inferencia bayesiana</strong></summary>

BayesAss, EEMS y muchos otros programas (BEAST, STRUCTURE, MrBayes…) estiman parámetros con **MCMC**: una cadena que "camina" por el espacio de valores posibles, de modo que, después de suficientes pasos, el tiempo que pasa en cada zona es proporcional a la probabilidad posterior de esos valores. Para que el resultado sea confiable, la cadena debe haber **convergido** (ya no depende de su punto de partida) y debe haber **explorado bien** el espacio. Tres decisiones controlan esto:

**1. Número de iteraciones.** No existe un número "correcto": depende de la cantidad de datos, del número de parámetros y de qué tan bien se mezcla la cadena. Más iteraciones nunca hacen daño (solo cuestan tiempo). La forma de saber si fueron suficientes es revisar la convergencia (punto 4).

**2. Burn-in (calentamiento).** Las primeras iteraciones dependen del punto de partida, que es arbitrario, y se descartan. Cuánto descartar es en parte una preferencia del investigador: un criterio frecuente es **quemar el 25 %** de la cadena, y como **mínimo un 10–15 %**. Pero el porcentaje no reemplaza a la revisión de la traza: si el log-likelihood todavía sube o baja después del burn-in, hay que descartar más o correr una cadena más larga.

**3. Frecuencia de muestreo (*thinning*).** Los pasos consecutivos de una cadena se parecen mucho entre sí (están autocorrelacionados), así que no tiene sentido guardarlos todos. Una buena regla es **guardar entre 1.000 y 10.000 muestras** de la cadena. Por ejemplo:

| Iteraciones | Muestrear cada | Muestras guardadas |
|---|---|---|
| 1.000.000 | 1.000 | 1.000 |
| 5.000.000 | 500 | 10.000 |
| 10.000.000 | 1.000 | 10.000 |

Nuestra corrida de BA3 (1 millón de iteraciones, burn-in de 100.000 = 10 %, muestreo cada 1.000) está en el límite inferior de ambas recomendaciones: suficiente para un taller, justo para un trabajo publicable.

**4. ¿Cómo revisar la convergencia?**
- **La traza**: graficar el log-likelihood a lo largo de la cadena (en BA3, el archivo `hi_chr1_demo.trace.txt`; se puede abrir en el programa [Tracer](https://beast.community/tracer)). Después del burn-in debería verse como una "oruga peluda": oscilando alrededor de un valor estable, sin tendencia.
- **El tamaño efectivo de muestra (ESS)**: cuántas muestras independientes equivalen a las que guardamos. Tracer lo calcula; como regla, se busca un ESS > 200 para cada parámetro.
- **Varias cadenas**: correr el mismo análisis con semillas distintas (o con distinto largo) y comprobar que llegan al mismo resultado. Es lo que hicimos con las 3 cadenas de EEMS y con la corrida de 5 millones de BA3.

</details>

El script pide **1 core**: BA3-SNPs usa un solo hilo, así que pedir más no lo acelera. Lancemos el trabajo:

```bash
cd /home/courses/${USER}/Day04/BA3
sbatch ba3_hi.sbatch
squeue -a --me
```

Para ver el avance y las tasas de aceptación (reemplacen `JOBID` por el número de su trabajo):

```bash
tail -5 /home/courses/${USER}/Day04/LOGS/ba3_JOBID.out
```

El análisis completo tarda **unos 20 minutos**. Mientras corre, aprendamos a leer su log y avancemos con la interpretación (sección 2.4) usando la corrida de respaldo; cuando el suyo termine, comparen ambos resultados. Cada línea del log se ve así:

```
logP(M): -53.51 logL(G): -147029.52 logL: -147083.03 % done: (1.00) % accepted: (0.29, 0.00, 0.46, 0.30, 0.00)
```

- `% done`: avance de la cadena (1.00 = terminó).
- `logL`: log-verosimilitud del estado actual. Si la cadena convergió, debería oscilar alrededor de un valor estable, sin una tendencia a subir o bajar.
- `% accepted`: tasas de aceptación, en este orden: **tasas de migración (m)**, ancestría de migrantes por individuo, **frecuencias alélicas (a)**, **coeficientes de endogamia (f)** y genotipos faltantes. Las que ajustamos con los deltas son la 1.ª, la 3.ª y la 4.ª: en nuestra corrida quedaron en 29 %, 46 % y 30 %, dentro del rango recomendado.

Al terminar, en la carpeta habrá dos archivos nuevos: `hi_chr1_BA3.txt` (el resultado) y `hi_chr1_demo.trace.txt` (la traza de la log-verosimilitud, para graficar la convergencia).

Copiemos ahora la corrida completa que preparamos con los mismos datos y parámetros, para avanzar con la interpretación mientras termina la suya (si el trabajo falla o se les hace tarde, pueden cancelarlo con `scancel JOBID` y quedarse con esta):

```bash
cp -r /home/courses/student24/Day04_Backup/BA3_OK /home/courses/${USER}/Day04/
ls /home/courses/${USER}/Day04/BA3_OK
```

#### 2.4 Interpretación de la Matriz de Migración

Al finalizar, BA3 escribe en `hi_chr1_BA3.txt` la matriz de tasas de migración. Busquemos esa sección:

```bash
cd /home/courses/${USER}/Day04/BA3_OK
grep -A 14 "Population Index" hi_chr1_BA3.txt
```

```
 Population Index -> Population Label:

 0->pop_1 1->pop_2 2->pop_3

 Migration Rates:

 m[0][0]: 0.9521(0.0304) m[0][1]: 0.0239(0.0223) m[0][2]: 0.0240(0.0220)
 m[1][0]: 0.0251(0.0234) m[1][1]: 0.9502(0.0320) m[1][2]: 0.0248(0.0231)
 m[2][0]: 0.0257(0.0238) m[2][1]: 0.0275(0.0256) m[2][2]: 0.9468(0.0334)

 Inbreeding Coefficients:

 pop_1 Fstat: 0.6585(0.0043)
 pop_2 Fstat: 0.6639(0.0044)
 pop_3 Fstat: 0.6633(0.0042)
```

Que se lee así: **m[población receptora][población de origen]: media (desviación estándar)**. Al comienzo del archivo, BA3 indica qué número corresponde a cada población (`pop_1`, `pop_2`, `pop_3`).

- **Las filas son las poblaciones receptoras** (las que reciben migrantes, o "sumideros") y **las columnas son las de origen** ("fuentes"). Por eso, cada fila suma 1: describe de dónde provienen los individuos de esa población.
- **La diagonal** (`m[i][i]`) es la proporción de individuos que **no** son migrantes (auto-reclutamiento). Valores altos (cercanos a 1) indican poblaciones aisladas.
- **Fuera de la diagonal**: `m[0][2] = 0.0240` significa que **el 2,4 % de los individuos de la población 0 (Quellón) serían migrantes recientes que llegaron desde la población 2 (Talca)**. El flujo va de la columna (2) hacia la fila (0).

Un error frecuente es leer la matriz al revés (filas = origen). La forma de comprobarlo: las filas suman 1; las columnas, no necesariamente.

**¿Qué nos dicen nuestros resultados?**
- Las tres localidades tienen un auto-reclutamiento de ~95 %.
- Todas las tasas de migración están entre 0,024 y 0,028, **con una desviación estándar casi del mismo tamaño** (~0,022–0,026). El intervalo aproximado (media ± 1,96 × DE) incluye el 0 en todos los casos: con estos datos, **no podemos distinguir la migración reciente de cero**, ni decir que una dirección sea mayor que otra.
- Que las seis tasas sean casi idénticas es otra señal de que los datos tienen poca información sobre la migración: cuando no hay señal, BA3 tiende a repartir la migración por igual entre todos los pares.
- ¿Y si la cadena fuera más larga? Repetimos el análisis con 5 millones de iteraciones (y 1 millón de burn-in): todas las tasas cambiaron menos de 0,005 (auto-reclutamiento 0,947–0,949; migraciones 0,025–0,027) y los F quedaron prácticamente iguales (0,66). Que dos cadenas de distinto largo coincidan es una buena señal de que el resultado es estable.

**¿Y el coeficiente de endogamia (F ≈ 0,66 en las tres localidades)?** Un F tan alto significaría poblaciones casi totalmente endogámicas, lo que no es creíble para una plaga abundante. La explicación está en cómo se generaron los genotipos: a baja cobertura, muchos heterocigotos se ven como homocigotos (con 2 lecturas, la mitad de los heterocigotos muestra un solo alelo; ¿recuerdan la "moneda" del día 2?). Al hacer el *hard calling*, faltan heterocigotos, y BA3 interpreta ese déficit como endogamia. Es un excelente ejemplo de por qué los genotipos duros desde lcWGS deben usarse con cautela.

#### 2.5 Visualización de Resultados en R

La salida estándar de BayesAss es una tabla de texto con medias y desviaciones estándar que puede resultar difícil de digerir a primera vista (sobre todo si se analizan múltiples poblaciones). Para transformar estos números en una historia biológica clara, dibujaremos un diagrama circular (*chord diagram*) con el script `Graph_BA3.R`.

El script ya tiene cargados los valores de nuestra corrida (`BA3_OK`). Cada **fila** de la matriz es una población receptora, igual que en la salida de BA3; si corrieron BA3 ustedes, pueden reemplazarlos por los suyos. El script transpone la matriz antes de dibujar, para que las flechas vayan **desde la población de origen hacia la receptora**.

Generaremos la figura **en el clúster**, con un ambiente de R que dejamos instalado en la cuenta `student24` (así nadie tiene que instalar paquetes). Dentro de un nodo de cómputo:

```bash
module purge
module load miniconda3/24.7.1-zen4-5
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /home/courses/student24/.conda/envs/rplots
```

```bash
cd /home/courses/${USER}/Day04/BA3_OK
cp /home/courses/${USER}/Day04/BA3/Graph_BA3.R .
Rscript Graph_BA3.R
```

El script guarda la figura en `ba3_chord.png`. Descárguenla a su computador (clic derecho → *Download…* en VS Code, o con `rsync`; ver la guía *Extras*) y ábranla.

<details>
<summary><strong>Alternativa: graficar en su propio computador</strong></summary>

Descarguen `Graph_BA3.R` del GitHub del curso y ábranlo en RStudio. Si es la primera vez que usan el paquete `circlize`, instálenlo eliminando el comentario `#` de la línea `install.packages(...)` al comienzo del script.

</details>

**¿Qué podemos decir de los resultados?**

- Simetría vs. Asimetría: ¿El flujo de individuos entre las poblaciones es bidireccional? Si vemos que una flecha es mucho más gruesa en un sentido que en el otro, estamos ante un potencial sistema de Fuente-Sumidero (*Source-Sink*).
- Auto-reclutamiento: ¿Qué tan grandes son los valores de la diagonal (o los bucles sobre la misma población)? Si son muy altos (ej. > 0.90), la población está funcionando de forma virtualmente aislada.
- Migración Significativa: BayesAss nos entrega la desviación estándar de cada estimación. Un intervalo aproximado es media ± 1,96 × DE: si ese intervalo incluye valores cercanos a 0, es probable que ese flujo sea ruido estadístico y no un evento biológico real.
- Observen el gráfico resultante para las tres poblaciones de la mosca de los cuernos. ¿Existe alguna población que esté actuando como el principal emisor de migrantes hacia las demás?
- Pensemos en los datos: 10 individuos por localidad, genotipos duros desde baja cobertura y ~29 % de datos faltantes. ¿Cuánta confianza le darían a tasas de migración del orden de 0,02–0,03?

### 3. EEMS: Modelando el Paisaje Genético

Mientras que BayesAss nos da tasas de migración entre grupos que nosotros definimos de antemano, EEMS (*Estimated Effective Migration Surfaces*) nos permite visualizar cómo varía la migración a través del espacio sin necesidad de asignar individuos a poblaciones a priori.

#### 3.1 ¿Cómo funciona y qué información utiliza?

EEMS utiliza un modelo de "aislamiento por distancia" (IBD) pero lo hace más complejo al añadir una superficie de migración. Imaginemos una red o grilla de nodos cubriendo el mapa donde viven las poblaciones:
- El Sustrato (Matriz de Disimilitud): A diferencia de BA3 que usa genotipos, EEMS utiliza una matriz de distancias genéticas calculada a partir de los SNPs. Mide qué tan diferentes son todos los pares de individuos.
- La Grilla (Demes): El programa coloca a los individuos en los nodos más cercanos de una grilla espacial. Luego, utiliza MCMC para estimar la "resistencia" al movimiento entre esos nodos.
- Barreras y Corredores:
    - Si dos individuos están geográficamente cerca pero son genéticamente muy distintos, EEMS identifica una barrera (baja migración, color naranja/café).
    - Si dos individuos están lejos pero se parecen genéticamente más de lo esperado por la distancia, EEMS identifica un corredor (alta migración, color azul).

#### 3.2 Preparación de los datos para lcWGS

Para EEMS utilizaremos nuestro set de datos de lcWGS (cobertura baja) de las 3 poblaciones. Dado que EEMS se basa en distancias genéticas, los datos de baja cobertura pueden ser ruidosos si no se manejan bien. Los archivos de entrada deben tener **el mismo prefijo** (aquí, `hi_chr1_EEMS`) y estas extensiones exactas:

- **Matriz de distancias** (`hi_chr1_EEMS.diffs`): una matriz de 30 × 30 (un valor por cada par de individuos), simétrica y con ceros en la diagonal. Para construirla, usando [**PCAngsd**](https://doi.org/10.1186/s12859-021-04375-2), se estimó una matriz de covarianza a partir de las *genotype likelihoods* inferidas por ANGSD; luego, a partir de esa covarianza, se calculó la distancia entre cada par de individuos. Esto es mucho más preciso que usar genotipos "duros" de baja calidad, ya que integra la incertidumbre del secuenciamiento.
- **Coordenadas** (`hi_chr1_EEMS.coord`): una línea por individuo, en el mismo orden que la matriz, con **longitud y latitud** (en ese orden: primero x, después y).
- **Polígono del hábitat** (`hi_chr1_EEMS.outer`): los vértices del área donde EEMS hará la inferencia, también en **longitud, latitud**, recorridos **en sentido antihorario** y repitiendo el primer punto al final para cerrar el polígono.
- **Parámetros** (`params.ini`).

Revisemos los archivos:

```bash
cd /home/courses/${USER}/Day04/EEMS
ls
head -3 hi_chr1_EEMS.coord
cat hi_chr1_EEMS.outer
```

Las 30 moscas provienen de **3 localidades** (10 individuos por localidad): Quellón, Quillota y Talca. Como no tenemos la coordenada exacta de cada individuo, a cada mosca le asignamos la coordenada de su localidad **más una pequeña "difusión"** aleatoria (de hasta ~1°). Así, los individuos de una misma localidad quedan repartidos entre demes vecinos de la grilla, en lugar de concentrarse en un solo punto.

Esta decisión tiene consecuencias que vale la pena discutir: como las moscas de una misma localidad son genéticamente muy parecidas, EEMS "ve" demes vecinos muy similares e infiere alta migración alrededor de cada localidad. La difusión, por lo tanto, influye en cómo se ven los mapas; por eso siempre hay que revisar si los patrones son significativos (sección 3.6).

**Ojo con el orden de las coordenadas.** Si el `.coord` está en latitud-longitud y el `.outer` en longitud-latitud (o viceversa), los individuos quedan fuera del polígono y EEMS igual corre, sin dar error, pero los asigna a los bordes de la grilla y el resultado no tiene sentido. Siempre revisen que ambos archivos usen el mismo orden. Una forma rápida: en Chile, la longitud está entre −76 y −66, y la latitud entre −56 y −17.

El archivo `params.ini`:

```bash
datapath = ./hi_chr1_EEMS
mcmcpath = ./hi_chr1_EEMS_output
nIndiv = 30
nSites = 4000
nDemes = 50
diploid = true
numMCMCIter = 10000000
numBurnIter = 3000000
numThinIter = 9999
```

- `datapath`: el prefijo de los archivos de entrada (sin extensión).
- `mcmcpath`: la carpeta donde se escribirán los resultados.
- `nIndiv` y `nSites`: número de individuos y de SNPs usados para la matriz.
- `nDemes`: número aproximado de nodos de la grilla.
- `numMCMCIter`, `numBurnIter` y `numThinIter`: largo de la cadena, burn-in y cada cuántas iteraciones se guarda una muestra.

<details>
<summary><strong>Plan B: copiar los resultados de EEMS desde <code>student24</code></strong></summary>

Si el clúster está lento o se cayó, el programa no corre en su cuenta, el análisis tarda demasiado y lo cancelaron (`Ctrl + C` o `scancel`), o simplemente se atrasaron, no se preocupen: copien la corrida completa que dejamos preparada y sigan con la interpretación y las figuras.

```bash
mkdir -p /home/courses/${USER}/Day04
cp -r /home/courses/student24/Day04_Backup/EEMS_OK /home/courses/${USER}/Day04/
ls /home/courses/${USER}/Day04/EEMS_OK
```

La carpeta contiene las 3 cadenas completas (`hi_chr1_EEMS_output-chain1`, `-chain2` y `-chain3`), además de los archivos de entrada y los parámetros de cada cadena.

Con esto pueden continuar directamente en la sección 3.5 (figuras en R) y 3.6 (lectura de los resultados).

</details>

#### 3.3 Ejecución de EEMS

Con nuestros datos (30 individuos y 50 demes), EEMS completa los 10 millones de iteraciones en **unos 2 minutos**, así que lo correremos completo.

1. Solicitar recursos a SLURM. EEMS usa un solo hilo, así que basta con pocos recursos:
```bash
srun -p mi100 --reservation=mi100_genom -n 1 -c 2 --mem=4G --time=02:00:00 --pty bash
```

2. Ejecutar EEMS. No necesitan compilar ni cargar módulos: usaremos el ejecutable compartido de `student24`, llamándolo por su ruta completa:

```bash
cd /home/courses/${USER}/Day04/EEMS

/home/courses/student24/software/eems/runeems_snps/src/runeems_snps --params params.ini
```

Al terminar, los resultados quedan en `hi_chr1_EEMS_output`. Revisen el resumen de la corrida:

```bash
cat hi_chr1_EEMS_output/eemsrun.txt
```

Al final de ese archivo están las **tasas de aceptación** de cada tipo de propuesta del MCMC y el log-likelihood final.

#### 3.4 Varias cadenas: ¿llegamos siempre al mismo resultado?

Un MCMC puede quedar "atrapado" en una solución que depende de su punto de partida. Por eso, la recomendación de los autores de EEMS es correr **varias cadenas independientes** (con distintas semillas) y comparar sus resultados. El script `eems_hi.sbatch` lanza 3 cadenas a la vez, como un *array* de SLURM (cada cadena es un trabajo de 1 core).

Como `sbatch` pide sus propios recursos, primero salgamos del nodo de cómputo con `exit` (así liberamos los cores del `srun` y no ocupamos 5 cores por persona) y lancemos el trabajo desde el nodo login:

```bash
exit          # salir del srun (el prompt debe volver a decir leftraru)
cd /home/courses/${USER}/Day04/EEMS
sbatch eems_hi.sbatch
squeue -a --me
```

Cuando terminen (un par de minutos), comparen el log-likelihood final de las 3 cadenas:

```bash
grep "Final log llike" hi_chr1_EEMS_output-chain*/eemsrun.txt
```

Si los valores son parecidos y los mapas de las 3 cadenas muestran el mismo patrón, podemos confiar más en el resultado. También dejamos una corrida de respaldo con 3 cadenas:

```bash
cp -r /home/courses/student24/Day04_Backup/EEMS_OK /home/courses/${USER}/Day04/
```

#### 3.5 Visualización de Resultados en R

Para dibujar los mapas usaremos la librería `rEEMSplots`, que no está en el repositorio oficial de R (CRAN) y depende de varias librerías espaciales. Para que nadie tenga que instalarla, la dejamos instalada en un ambiente de R en la cuenta `student24`: generaremos las figuras **en el clúster** y luego solo descargaremos las imágenes.

1. Dentro de un nodo de cómputo (si salieron del `srun`, pidan uno nuevo como en la sección 3.3), vayan a la carpeta con los resultados de las 3 cadenas y copien ahí el script `Graph_EEMS.R`:

```bash
cd /home/courses/${USER}/Day04/EEMS_OK
cp /home/courses/${USER}/Day04/EEMS/Graph_EEMS.R .
```

(Si quieren graficar sus propias cadenas, hagan lo mismo en `/home/courses/${USER}/Day04/EEMS`.)

2. Activen el ambiente de R compartido y ejecuten el script:

```bash
module purge
module load miniconda3/24.7.1-zen4-5
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /home/courses/student24/.conda/envs/reems

Rscript Graph_EEMS.R
ls mapas_eems*
```

El script combina las 3 cadenas y genera automáticamente las figuras (en formato `.png`) de:
- Migración (m): Identificación de barreras y corredores.
- Diversidad (q): Heterocigosidad a través del paisaje.
- Diagnósticos: Gráficos de convergencia y ajuste del modelo.

3. Descarguen las figuras a su computador (clic derecho → *Download…* en VS Code, o con `rsync`; ver la guía *Extras*) y ábranlas.

<details>
<summary><strong>Alternativa: graficar en su propio computador</strong></summary>

Si prefieren trabajar en RStudio, descarguen la carpeta `EEMS_OK` completa y el script `Graph_EEMS.R` del GitHub del curso. Al comienzo del script están los comandos para instalar `rEEMSplots` desde el GitHub de su desarrolladora (necesitan `devtools` y, en Windows, Rtools; en macOS, las *Command Line Tools* de Xcode). Fijen la carpeta `EEMS_OK` como directorio de trabajo y ejecuten el script.

</details>

#### 3.6 Cómo leer los resultados

Antes de mirar los colores, revisemos si podemos confiar en la corrida:

1. **`pilogl01` (*trace plot*)**: la evolución del log-posterior, una línea por cadena. En nuestra corrida, las 3 cadenas oscilan alrededor del mismo valor (~380), mezcladas entre sí y sin tendencia a subir o bajar: **las cadenas convergieron**.

2. **`rdist01` y `rdist02`** (ajuste del modelo): comparan la disimilitud observada (eje Y) con la que predice EEMS (eje X), entre pares de demes (α, β) y dentro de cada deme (α). Si los puntos siguen la diagonal, el modelo describe bien los datos. En `rdist01` se ven **dos nubes**: a la izquierda, pares de demes de la misma localidad o de localidades cercanas (disimilitud baja); a la derecha, pares que involucran a Quellón (disimilitud alta). Los puntos de la izquierda se dispersan bastante (incluso con valores negativos) porque varios demes tienen solo 2 o 3 individuos: con tan pocas moscas, la estimación es ruidosa.

3. **`rdist03`** (aislamiento por distancia): la disimilitud entre demes frente a la distancia geográfica real. Los pares a menos de ~500 km (dentro de una localidad, o Quillota–Talca) tienen disimilitudes cercanas a 0; los pares a más de ~650 km (todos con Quellón) están entre ~0,05 y 0,20. **La diferenciación genética aumenta con la distancia**: es el patrón de aislamiento por distancia (IBD), con un "salto" entre el grupo del norte (Quillota y Talca) y Quellón.

Ahora sí, los mapas (los círculos negros son los demes con muestras; su tamaño indica cuántos individuos tienen):

4. **`mrates01`** (superficie de migración, log₁₀(m)): blanco = la migración esperada solo por la distancia; naranja = menor (posible barrera); azul = mayor (posible corredor). Vemos **zonas celestes alrededor de Quillota–Talca y de Quellón**, y una **franja naranja entre Talca y Quellón** (aprox. entre los 37° y 41° S).

5. **`mrates02`**: la probabilidad posterior de que la migración sea distinta de la esperada (solo se colorean las zonas con probabilidad > 0,9). **El mapa está completamente en blanco**: ni la franja naranja ni las zonas celestes son significativas.

6. **`qrates01` y `qrates02`** (diversidad, log₁₀(q)): pequeñas diferencias (la escala va solo de −0,1 a 0,1) y el mapa de probabilidades en blanco: **no hay diferencias de diversidad que se puedan distinguir**.

**¿Qué concluimos?** El mapa de migración sugiere un patrón (conectividad dentro de cada región y menos flujo entre el centro y el sur), pero **ninguna zona alcanza una probabilidad posterior alta**. Lo que sí es claro es el aislamiento por distancia: Quillota y Talca se parecen entre sí, y Quellón, a más de 650 km, es más distinto. Esto coincide con BA3, que tampoco encontró migración reciente distinguible de cero.

Además, recuerden que parte del patrón "celeste" depende de la difusión que aplicamos a las coordenadas (sección 3.2): al repartir moscas casi idénticas entre demes vecinos, EEMS infiere alta migración entre ellos.

**Preguntas para discutir:**
- Con solo 3 puntos de muestreo alineados de norte a sur, ¿podría EEMS detectar una barrera entre Talca y Quellón aunque existiera? ¿Qué necesitaríamos muestrear?
- El polígono del hábitat (`.outer`) es un rectángulo que incluye océano y parte de Argentina. ¿Cómo afecta eso al modelo? ¿Cómo lo dibujarían para una mosca asociada al ganado?
- ¿Es coherente el resultado de EEMS con la matriz de migración de BA3?

