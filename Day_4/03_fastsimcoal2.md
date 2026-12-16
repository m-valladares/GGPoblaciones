# Taller: Inferencia demográfica basada en modelos con fastsimcoal2

**Día 4 (tarde) · Genómica de la invasión · Modelo de estudio:** *Rattus rattus*, poblaciones de Santiago y Brasil

**Objetivos:**
1. Revisar la calidad de un SFS antes de usarlo (y ver qué pasa cuando no se filtra).
2. Contrastar dos hipótesis explícitas: población de tamaño **constante** frente a un **cuello de botella** (la invasión).
3. Elegir el modelo con réplicas y AIC, comparar Santiago con Brasil y graficar la historia demográfica.

Moisés ya mostró métodos **sin modelo** (StairwayPlot, GONE) que describen cómo cambió Ne en el tiempo. Aquí hacemos lo complementario: **definimos escenarios y los comparamos**.

> **Cómo leer este práctico**
> - Los bloques que dicen `bash` son **comandos**: se copian y se pegan en la terminal.
> - Los bloques dentro de un recuadro **Note** son **salidas de ejemplo** o fragmentos de archivos: **no se copian**.
> - Cada bloque que genera archivos parte con `cd ~/Day04_fsc/fsc_taller`. La carpeta `Data/` es del instructor y es de **solo lectura**.
> - Al pegar un bloque largo (los que escriben archivos con `cat <<EOL`), la terminal a veces muestra el texto desordenado. No es un error: revisen con `ls` que el archivo se haya creado.
> - La sesión interactiva dura 2 horas. Si se corta (`CANCELLED ... DUE TO TIME LIMIT`), pidan el nodo de nuevo y vuelvan a correr el bloque del ambiente de la sección 0, **incluida la línea `S=...`**: varios comandos la usan.

 ---

## 0. Ingreso al nodo de cómputo y ambiente

Primero solicitamos recursos interactivos en el clúster:

```bash
srun -p mi100 --reservation=mi100_genom --pty --mem=2G -n 1 -c 1 --time=02:00:00 /bin/bash
```

Esperen a que el prompt cambie de `leftraru` a un nodo (`gn0XX`). Luego activamos el ambiente del curso (ver `00_Ambiente_de_trabajo.md`):

```bash
module load miniconda3
eval "$(conda shell.bash hook)"
conda activate /home/courses/student26/bin_taller/env_ggp
export LANG=C.UTF-8          # para que las tildes salgan bien en los gráficos

# Verificar que funciona (fsc27 es el motor de simulación)
which fsc27
# Salida esperada: /home/courses/student26/bin_taller/env_ggp/bin/fsc27

# Atajo a los scripts del curso
S=/home/courses/student26/bin_taller/scripts
```

Creamos la carpeta de trabajo y traemos los datos con un enlace simbólico:

```bash
mkdir -p ~/Day04_fsc/fsc_taller/logs
cd ~/Day04_fsc
ln -s /home/courses/student26/Day04_fsc/Data Data     # datos del instructor (solo lectura)
cd fsc_taller
cp ../Data/Santiago_MAFpop0.obs ../Data/Brasil_MAFpop0.obs .
ls -l
```

## 1. El input de fastsimcoal2: el SFS

A diferencia de otros programas que leen todas las secuencias (archivos gigantes), fastsimcoal2 resume toda la variabilidad genómica en una tabla compacta: el **SFS** (*Site Frequency Spectrum*, espectro de frecuencias alélicas).

### 1.1 Concepto: ¿plegado o desplegado?

El SFS es un histograma que dice cuántos sitios del genoma tienen un alelo en 0, 1, 2… copias dentro de la muestra. Hay dos formas de construirlo, y eso define el nombre del archivo:

- **Desplegado (*unfolded*):** sabemos cuál es el estado ancestral, gracias a un grupo externo, y contamos el alelo **derivado**.
  - Nombre del archivo: `_DAFpop0.obs` (*Derived Allele Frequency*).
  - Ventaja: es más informativo, porque distingue variantes derivadas raras de variantes derivadas casi fijadas.
- **Plegado (*folded*):** no sabemos cuál es el ancestral y contamos el alelo **menor** (el menos común).
  - Nombre del archivo: `_MAFpop0.obs` (*Minor Allele Frequency*).
  - "Doblamos" el histograma porque no distinguimos p de q.

**En este taller usamos el SFS plegado (MAF).** Para desplegar un SFS hay que saber, en cada sitio, cuál de los dos alelos es el **ancestral**. Eso se infiere mirando qué alelo tiene una especie cercana (el grupo externo): si el grupo externo tiene una A y nuestras ratas tienen A y G, asumimos que A es el ancestral y G la mutación nueva (derivada). A este paso se le llama **polarizar**. No hay que confundirlo con **fasear**, que es reconstruir qué alelos van juntos en el mismo cromosoma de un individuo; el SFS no necesita fase.

El problema aparece cuando el grupo externo nos engaña: porque es muy lejano, porque en ese sitio también mutó, o porque está mal alineado. Imaginen un sitio donde la mutación G apareció hace poco y está en 1 de las 14 copias. Si el grupo externo tiene G, el programa cree que el ancestral es G y que la mutación es A, que está en 13 de 14. Un sitio que debía ir en la clase 1 termina en la clase 13. Con muchos sitios así, las clases altas del SFS se llenan y aparece una "U" en el extremo derecho.

Para nuestra rata, la especie más cercana con datos es tan cercana a *R. rattus* que comparte con ella polimorfismos ancestrales: en muchos sitios puede tener cualquiera de los dos alelos, y entonces no dice cuál es el ancestral. El SFS **plegado** evita el problema: en vez de preguntar cuál alelo es el derivado, cuenta el alelo **menos frecuente**. El sitio del ejemplo queda en la clase 1 sea cual sea el ancestral, porque 1 de 14 y 13 de 14 se "doblan" en la misma clase. Se pierde información (no distinguimos variantes derivadas raras de casi fijadas), pero no hay error de polarización.

### 1.2 ¿Cómo se construyó? ANGSD desde los BAM

Estos datos son de **baja cobertura**, así que el SFS no se construyó desde un VCF con genotipos llamados, sino con **ANGSD**, que trabaja con las **probabilidades de genotipo** de cada individuo directamente desde los BAM. Por eso los valores tienen decimales: son sumas de probabilidades, no conteos enteros.

Son los mismos individuos y BAM del práctico de ROH: **7 ratas de Santiago (3,0–4,0×) y 7 de Brasil (3,2–4,1×)**, alineadas contra Rrattus_CSIRO_v1. Ayer vimos por qué conviene ANGSD con esta cobertura: al llamar genotipos, el programa asigna heterocigotos que las lecturas no muestran (el 25 % de los genotipos con una sola lectura). ANGSD no decide el genotipo; suma la probabilidad de cada uno.

Esta es la lista de comandos para que puedan replicarlo con sus datos. **NO CORRAN ESTO** (con 7 individuos de genoma completo tarda horas):

```bash
# ------------ 1. SAF por población (verosimilitudes de frecuencia por sitio) ------------
# -anc: genoma usado para orientar los alelos (aquí da igual, porque luego plegamos)
# -minMapQ / -minQ: calidad mínima de mapeo y de base
# -uniqueOnly -remove_bads: lecturas que mapean en un solo lugar y sin flags de error
# -C 50 -baq 1: corrigen la calidad de mapeo y de base cerca de indels
# -minInd: exigimos que TODOS los individuos tengan datos en el sitio
# -setMinDepth / -setMaxDepth: límites de profundidad total (el máximo, p. ej. el percentil 99,
#   elimina regiones duplicadas o colapsadas, que acumulan lecturas de más)
# -sites: lista de sitios permitidos (aquí: autosomas, sin regiones con exceso de heterocigotos = parálogos)
#angsd -bam santiago.bamlist -ref $REF -anc $REF -out Santiago \
#      -minMapQ 30 -minQ 20 -uniqueOnly 1 -remove_bads 1 -C 50 -baq 1 \
#      -minInd 7 -setMinDepth 7 -setMaxDepth $DP_MAX -sites sitios_ok.txt \
#      -doSaf 1 -GL 2 -P 8

# ------------ 2. SFS plegado a partir del SAF ------------
#realSFS Santiago.saf.idx -fold 1 -P 8 > Santiago.sfs

# ------------ 3. Formatear para fastsimcoal2 ------------
# Una línea "1 observation", una línea con los nombres d0_0 d0_1 ... y una línea con los valores
```

### 1.3 ¿Qué hay dentro del archivo?

```bash
cd ~/Day04_fsc/fsc_taller
cat Santiago_MAFpop0.obs
```

Verán tres líneas: `1 observation`, los nombres de las clases y los valores:

- `d0_0`: sitios donde el alelo menor aparece 0 veces (**monomórficos**: ¡la gran mayoría!)
- `d0_1`: sitios donde el alelo menor aparece 1 vez (**singletons**)
- … hasta `d0_7`: el alelo menor está en 7 de las 14 copias (la clase central, n/2)

Los 14 son copias haploides: **7 individuos diploides × 2**.

### 1.4 Ejercicio: control de calidad del SFS

En `../Data/Santiago_SFS_sin_filtros.obs` hay un SFS de la **misma población**, construido sin filtros de profundidad, sin `-minInd` y sin excluir parálogos. Comparémoslos.

El script de R hace cinco cosas:
1. **Lee los dos SFS** (función `lee`): toma la tercera línea del `.obs` (los valores) y la separa en números.
2. **Pliega el SFS sin filtros** (función `plegar`). El antiguo es desplegado (clases 0 a 14) y el corregido es plegado (0 a 7). Para compararlos, sumamos cada clase *i* con su espejo *n − i*: la 1 con la 13, la 2 con la 12, y así. La 7 (n/2) no tiene pareja y queda igual.
3. **Imprime los monomórficos** (la clase 0) de cada uno, para comparar el denominador.
4. **Calcula el SFS neutral esperado**: lo que se esperaría en una población de tamaño constante en equilibrio. Para un SFS plegado con n = 14 copias, la clase *i* es proporcional a 1/*i* + 1/(14 − *i*). Es nuestra referencia de "normalidad".
5. **Grafica la proporción** de sitios en cada clase, solo entre los polimórficos (clases 1 a 7). Usamos proporciones y no conteos porque los SFS tienen distinto número de sitios: así comparamos la **forma** del espectro.

```bash
cd ~/Day04_fsc/fsc_taller
cat <<'EOL' > qc_sfs.R
suppressPackageStartupMessages({ library(ggplot2) })
options(bitmapType = "cairo")
lee <- function(f) as.numeric(strsplit(readLines(f)[3], "\\s+")[[1]])
viejo <- lee("../Data/Santiago_SFS_sin_filtros.obs")      # desplegado, clases 0..14
nuevo <- lee("Santiago_MAFpop0.obs")                      # plegado, clases 0..7
n <- 14
# Plegamos el viejo para comparar: la clase i se suma con la clase n-i
plegar <- function(x) { f <- x[1:(n/2 + 1)]; for (i in 1:(n/2 - 1)) f[i + 1] <- x[i + 1] + x[n - i + 1]; f }
viejo_f <- plegar(viejo)

cat(sprintf("Sitios monomórficos: sin filtros = %s | corregido = %s\n",
            format(viejo[1], big.mark = ".", decimal.mark = ","), format(round(nuevo[1]), big.mark = ".", decimal.mark = ",")))
# SFS neutral esperado (tamaño constante, en equilibrio), plegado
i <- 1:7; neutro <- ifelse(i < n/2, 1/i + 1/(n - i), 1/i)
d <- rbind(data.frame(clase = 1:7, prop = viejo_f[2:8] / sum(viejo_f[2:8]), SFS = "Sin filtros"),
           data.frame(clase = 1:7, prop = nuevo[2:8] / sum(nuevo[2:8]), SFS = "Corregido"),
           data.frame(clase = i, prop = neutro / sum(neutro), SFS = "Neutral esperado"))
p <- ggplot(d, aes(factor(clase), prop, fill = SFS)) + geom_col(position = "dodge") +
  scale_fill_manual(values = c("Corregido" = "#F8766D", "Sin filtros" = "#00BFC4", "Neutral esperado" = "grey60")) +
  labs(x = "Copias del alelo menor (de 14)", y = "Proporción de sitios polimórficos",
       title = "Control de calidad del SFS – Santiago") + theme_minimal(base_size = 13)
ggsave("QC_SFS.png", p, width = 8, height = 5, bg = "white")
cat("Listo: QC_SFS.png\n")
EOL
Rscript qc_sfs.R
```

Abran `QC_SFS.png`. Deberían ver algo así:

> [!NOTE]
> ```text
> Clase           1     2     3     4     5     6     7
> Corregido     0,55  0,12  0,09  0,08  0,07  0,07  0,03
> Sin filtros   0,24  0,19  0,15  0,13  0,12  0,11  0,06
> Neutral       0,34  0,18  0,13  0,11  0,10  0,10  0,04
> ```

Tres cosas que mirar:
- **El SFS sin filtros se parece más al neutral que el corregido.** Esa es la trampa: un SFS con artefactos puede verse "más normal". Tiene menos singletons y más variantes de frecuencia intermedia y alta.
- **El SFS corregido tiene un exceso fuerte de singletons** (0,55 frente a 0,34 esperado). Puede ser una señal demográfica real, como una expansión, o un efecto de los errores de secuenciación a baja cobertura, que aparecen como singletons falsos. Lo veremos de nuevo al revisar el ajuste de los modelos (sección 4.5).
- **La diferencia más grande no se ve en el gráfico**, porque no incluye la clase 0: está en el número de monomórficos que imprime el script.

Miren también el SFS sin filtros tal como viene, desplegado:

```bash
cd ~/Day04_fsc/fsc_taller
cat ../Data/Santiago_SFS_sin_filtros.obs
```

**Preguntas** (piénsenlas antes de abrir la respuesta):

**1. El denominador. El SFS sin filtros tiene ~70 veces menos sitios monomórficos (d0_0). Si la diversidad por sitio es (sitios variables) / (sitios totales), ¿qué le pasa a π? ¿Y al Ne que estimaría fastsimcoal2?**

<details>
<summary><b>Ver respuesta</b></summary>

Con menos sitios en el denominador, la misma cantidad de sitios variables da una diversidad por sitio **mucho más alta**. Como π ≈ 4Neμ, y μ es fija, un π inflado se traduce en un **Ne inflado** en proporción. Si casi todo el denominador son sitios monomórficos, tener ~70 veces menos inflaría π y Ne en un orden de magnitud parecido.

La regla: los sitios monomórficos tienen que pasar **los mismos filtros** que los variables. Si no, se mezclan dos denominadores distintos.

</details>

**2. Las frecuencias intermedias. Un sitio que en realidad son dos copias del genoma aparece como heterocigoto en muchos individuos, y su alelo "menor" queda en frecuencias intermedias. ¿Qué historia demográfica creería fastsimcoal2 si viera ese exceso?**

<details>
<summary><b>Ver respuesta</b></summary>

Un exceso de variantes de frecuencia intermedia es la firma de una **contracción** de la población (un cuello de botella reciente pierde primero las variantes raras), o de estructura poblacional. fastsimcoal2 inventaría un cuello de botella que no existió, o lo haría más fuerte de lo que fue.

</details>

**3. El extremo derecho. En el SFS sin filtros desplegado, las clases 12, 13 y 14 vuelven a subir. ¿Qué error produce esa "U"?**

<details>
<summary><b>Ver respuesta</b></summary>

Un error de **orientación**. Para desplegar el SFS se asumió que el alelo de la referencia es el ancestral. Donde la rata de la referencia tenía el alelo nuevo (o donde la referencia tiene un error), todas nuestras ratas aparecen con el alelo "derivado" en casi todas sus copias, y esos sitios caen en las clases altas. Por eso el extremo derecho sube. Plegar el SFS elimina el problema, porque ya no importa cuál alelo es el ancestral.

</details>

**4. ¿Qué filtros de la sección 1.2 corrigen cada problema?**

<details>
<summary><b>Ver respuesta</b></summary>

- **El denominador:** `-minInd` y `-setMinDepth`, que aplican el mismo criterio a sitios variables y monomórficos.
- **Las frecuencias intermedias (parálogos):** `-sites` (excluye regiones con exceso de heterocigotos), `-setMaxDepth` (excluye regiones con lecturas de más) y `-uniqueOnly`.
- **La "U" del extremo derecho:** plegar (`-fold 1`), o polarizar con un grupo externo.
- **Singletons falsos por errores de secuenciación:** `-minQ`, `-minMapQ`, `-baq` y `-C 50`.

</details>

**5. El SFS sin filtros se parece más al neutral esperado. ¿Significa que es mejor?**

<details>
<summary><b>Ver respuesta</b></summary>

No. Parecerse al neutral no es un criterio de calidad. Varios artefactos pueden compensarse: los parálogos suben las frecuencias intermedias, la falta de filtros de calidad cambia los singletons, y el resultado se ve "normal" por casualidad. La calidad de un SFS se juzga por **cómo se construyó**, no por su forma. Si lo eligiéramos por parecerse al neutral, estaríamos eligiendo el resultado antes de analizar los datos.

</details>

> Este es probablemente el paso más importante si van a construir su propio SFS: un SFS con artefactos produce fechas y tamaños poblacionales equivocados **sin dar ningún mensaje de error**.

## 2. Definición de los modelos demográficos

Antes de escribir los archivos, lean esto con atención. El 90% de los errores en fastsimcoal2 ocurren por no respetar estas tres reglas:

- **El nombre:** el archivo de entrada TIENE que terminar en `_MAFpop0.obs` (o `_DAFpop0.obs` si es desplegado; `_jointMAFpop1_0.obs` si son dos poblaciones). Si le cambian el nombre a `midato.obs`, el programa no lo encontrará.
- **Sin espacios:** nunca usen espacios en nombres de archivos o carpetas. Usen `_` (guion bajo).
- **Coherencia:** el prefijo del `.obs` debe ser IDÉNTICO al del `.tpl` y el `.est`.

Para comunicarse con fastsimcoal2 se necesitan dos archivos que trabajan en equipo. Piensen en esto como construir una casa:

- **El `.tpl` (*template*, plantilla) es el PLANO DEL ARQUITECTO.** Define la estructura de la población, cuántos cromosomas muestreamos y, lo más importante, qué eventos ocurrieron en el pasado (migraciones, colapsos, separaciones).
- **El `.est` (*estimation*) son las REGLAS DE BÚSQUEDA.** Aquí le decimos al programa: *"No sé exactamente cuántas ratas hay, pero busca un número entre 10 mil y 2 millones"*.

### 2.1 El archivo .tpl, línea por línea

El `.tpl` describe la historia **desde el presente (tiempo 0) hacia el pasado**.

**Population effective sizes (number of genes): `NCUR`**
- Es el tamaño poblacional efectivo actual (Ne).
- **¿Por qué dice "number of genes"?** Porque el programa trabaja en **unidades haploides**. Si la población tiene 190.000 individuos diploides, el valor de NCUR que estimará será 380.000.

**Sample sizes: `14`**
- Es el número de copias haploides muestreadas. Con 7 individuos diploides, ponemos 14.
- Tiene que coincidir con el tamaño del SFS (las clases 0 a 14 del SFS desplegado, o 0 a 7 del plegado).

**historical event: la sección crítica**

Cada evento histórico es una fila con 7 columnas:

> [!NOTE]
> ```plaintext
> TIEMPO  SRC   SINK  MIG   SIZE    GROWTH  MIG-MAT
> TBOT    0     0     0     RESBOT  0       0
> ```

1. **TIEMPO (`TBOT`):** ¿hace cuántas generaciones ocurrió? (contado hacia atrás).
2. **SRC (*source*) / SINK (destino):** se usan para fusiones de poblaciones. Si la población 0 se une a la 1 hacia el pasado, se pone `0 1`. Aquí es `0 0` porque hay una sola población.
3. **MIG (migrantes):** proporción de linajes que pasan de SRC a SINK.
4. **SIZE (`RESBOT`): ¡clave!** El cambio de tamaño **no** se pone como número absoluto, sino como **proporción respecto del tamaño en ese momento**. Si `RESBOT = 0.01`, la población queda en el 1% del tamaño que tenía.
5. **GROWTH:** nueva tasa de crecimiento exponencial (0 = tamaño constante).
6. **MIG-MAT:** cambiar a otra matriz de migración (si hubiera).

**Number of independent loci [chromosome]: `1 0`**
- El primer número (1) es cuántos "cromosomas" o bloques independientes simular.
- El segundo (0) indica si tienen la misma estructura (0) o distinta (1).
- Con datos de SFS de todo el genoma, todo se trata como un solo set de parámetros.

**Per chromosome: Number of contiguous linkage blocks: `1`**
- Dentro de ese "cromosoma", ¿cuántos bloques con distinta tasa de recombinación o mutación? Con 1, todo el segmento sigue las mismas reglas.

**per Block: `FREQ 1 0 2.96e-9 OUTEXP`**

| Campo | Valor | Significado |
|---|---|---|
| Tipo de dato | `FREQ` | Frecuencias alélicas (SFS). Otros tipos son `DNA` o `MSAT` |
| Número de loci | `1` | Con SFS se pone 1: el SFS ya resume todos los SNPs |
| Tasa de recombinación | `0` | Se asume que los sitios del SFS son independientes |
| Tasa de mutación | `2.96e-9` | Por sitio por generación; define la escala de todo (ver 2.3) |
| `OUTEXP` | opcional | Escribe el SFS **esperado** bajo los mejores parámetros, para revisar el ajuste |

### 2.2 El archivo .est

Aquí se definen las variables que usamos en el `.tpl` (NCUR, TBOT, etc.).

**Distribuciones de búsqueda:** ¿cómo explora el programa los valores posibles?

1. **`unif` (uniforme):** "cualquier valor entre 10 y 2000 tiene la misma probabilidad". Útil para **tiempos**.
2. **`logunif` (log-uniforme):** "es igual de probable que sea 10, 100, 1.000 o 10.000". Vital para **tamaños poblacionales**, que pueden variar en órdenes de magnitud.

El `1` al inicio de cada línea indica que el parámetro es entero, y `output` que se reporte en los resultados.

**Parámetros complejos:** a veces necesitamos calcular valores a partir de otros para evitar escenarios imposibles.

- **Problema:** si le decimos al programa "busca el inicio del cuello de botella (TBOT) entre 10 y 2000" y "busca el fin (TEND) entre 10 y 2000", podría probar un TEND más reciente que TBOT. ¡Eso es viajar al futuro!
- **Solución:** definimos la **duración** (LBOT) y calculamos `TEND = TBOT + LBOT`. Así el fin del evento siempre es más antiguo que el inicio.

### 2.3 Supuestos: mutación y tiempo generacional

- **Tasa de mutación:** μ = 2,96 × 10⁻⁹ por sitio por generación (Yu et al. 2022, a partir de Deinum et al. 2015, calibrada con la divergencia rata-ratón).
- **Tiempo generacional:** 0,5 años (2 generaciones por año).

> **¿Por qué importa el μ?** Ne y los tiempos escalan con 1/μ. Si usáramos μ = 2,5 × 10⁻⁸ (una tasa habitual en mamíferos, unas 8 veces mayor), el mismo SFS daría tamaños y tiempos 8 veces menores: el Ne de Santiago bajaría de ~190.000 a ~23.000 diploides, y un evento estimado hace 8.000 generaciones quedaría en ~950, justo en la fecha de llegada de la rata. El μ no es un detalle: define la escala de toda la historia demográfica.

Con π ≈ 0,0023 en Santiago: Ne ≈ π / (4μ) ≈ 190.000 diploides, unas 380.000 copias. Por eso los rangos de búsqueda de los tamaños van de 10⁴ a 2 × 10⁶ copias.

### 2.4 Preparar los inputs

Cada modelo necesita su propia copia del `.obs` con el prefijo correcto:

```bash
cd ~/Day04_fsc/fsc_taller
for POP in Santiago Brasil; do
  cp ${POP}_MAFpop0.obs ${POP}_CONST_MAFpop0.obs
  cp ${POP}_MAFpop0.obs ${POP}_BOT1_MAFpop0.obs
done
ls -lh *.obs
```

### 2.5 Modelo A: población constante (hipótesis nula)

El modelo más simple: la población ha tenido el mismo tamaño desde siempre.

```bash
cd ~/Day04_fsc/fsc_taller
for POP in Santiago Brasil; do
cat <<EOL > ${POP}_CONST.tpl
//Number of population samples (demes)
1
//Population effective sizes (number of genes)
NCUR
//Sample sizes
14
//Growth rates : negative growth implies population expansion
0
//Number of migration matrices : 0 implies no migration
0
//historical event: time, source, sink, migrants, new size, new growth rate, migr. matrix
0 historical event
//Number of independent loci [chromosome]
1 0
//Per chromosome: Number of contiguous linkage Block
1
//per Block: data type, num loci, rec. rate and mut rate + optional parameters
FREQ 1 0 2.96e-9 OUTEXP
EOL

cat <<EOL > ${POP}_CONST.est
// Priors and rules file
[PARAMETERS]
//#isInt? #name #dist.#min #max
//output
1 NCUR logunif 10000 2000000 output

[RULES]

[COMPLEX PARAMETERS]
EOL
done
```

> **Ojo con el tamaño de muestra:** si Brasil tuviera otro número de individuos en el SFS, habría que cambiar `14`. Revisen cuántas clases tiene `Brasil_MAFpop0.obs` (8 clases plegadas = 14 copias).

### 2.6 Modelo B: cuello de botella (la invasión)

Asumimos que la población ancestral (NANC) era grande, que se redujo drásticamente (NBOT) al llegar, hace TBOT generaciones, y que desde entonces creció hasta NCUR.

Hacia el pasado se lee así: hoy hay NCUR; en TBOT la población cae a NBOT; se mantiene así LBOT generaciones; y en TEND vuelve a NANC.

```bash
cd ~/Day04_fsc/fsc_taller
for POP in Santiago Brasil; do
cat <<EOL > ${POP}_BOT1.est
// Priors and rules file
[PARAMETERS]
//#isInt? #name #dist.#min #max
//output
1 NANC logunif 10000 2000000 output
1 NCUR logunif 10000 2000000 output
1 NBOT logunif 100 100000 output
1 TBOT unif 10 5000 output
1 LBOT unif 1 100 output

[RULES]

[COMPLEX PARAMETERS]
// Fin del cuello de botella (siempre más antiguo que el inicio)
0 TEND = TBOT + LBOT output
// Proporción de reducción (tamaño en el cuello / tamaño actual)
0 RESBOT = NBOT / NCUR hide
// Proporción de recuperación hacia el pasado (ancestral / cuello)
0 RESANC = NANC / NBOT hide
EOL

cat <<EOL > ${POP}_BOT1.tpl
//Number of population samples (demes)
1
//Population effective sizes (number of genes)
NCUR
//Sample sizes
14
//Growth rates
0
//Number of migration matrices
0
//historical event: time, source, sink, migrants, new size, new growth rate, migr. matrix
2 historical event
TBOT 0 0 0 RESBOT 0 0
TEND 0 0 0 RESANC 0 0
//Number of independent loci [chromosome]
1 0
//Per chromosome: Number of contiguous linkage Block
1
//per Block: data type, num loci, rec. rate and mut rate + optional parameters
FREQ 1 0 2.96e-9 OUTEXP
EOL
done
ls *.tpl *.est
```

- **TBOT:** ocurre el cuello de botella (el tamaño se reduce a RESBOT).
- **TEND:** termina el cuello de botella hacia el pasado (el tamaño vuelve a NANC mediante RESANC).
- `hide` calcula el parámetro pero no lo muestra en los resultados.

> **Ojo:** los rangos del `.est` definen dónde **empieza** la búsqueda, no un límite estricto. Si el máximo de verosimilitud está fuera del rango, el optimizador puede salir de él. Si sus resultados quedan fuera del rango, o pegados a uno de sus bordes, es una señal de que el rango estaba mal elegido.

## 3. Ejecución de los modelos

### 3.1 Una corrida a mano, paso a paso

Antes de automatizar nada, corramos **una vez** el modelo constante de Santiago y veamos qué hace el programa. Cada corrida va en su propia carpeta, porque fastsimcoal2 escribe varios archivos de salida y no queremos mezclarlos.

```bash
cd ~/Day04_fsc/fsc_taller
mkdir -p prueba_CONST && cd prueba_CONST

# fastsimcoal2 necesita los tres archivos con el MISMO prefijo, en la carpeta donde corre
cp ../Santiago_CONST.tpl ../Santiago_CONST.est .
cp ../Santiago_MAFpop0.obs Santiago_CONST_MAFpop0.obs
ls
```

Ahora sí, corremos. Usamos pocos ciclos para que termine rápido:

```bash
fsc27 -t Santiago_CONST.tpl -e Santiago_CONST.est -m -n 1000 -L 10 -M -c 1
```

¿Qué significa cada opción?

| Opción | Significado |
|---|---|
| `-t` | el archivo de plantilla (`.tpl`) |
| `-e` | el archivo de reglas de búsqueda (`.est`) |
| `-m` | el SFS es **plegado** (MAF). Con un SFS desplegado sería `-d` |
| `-n 1000` | simulaciones coalescentes por ciclo para aproximar el SFS esperado. Más simulaciones = estimación más precisa, pero más lenta |
| `-L 10` | ciclos de optimización dentro de **una** corrida. Ojo: **no son réplicas** |
| `-M` | estimar los parámetros por máxima verosimilitud |
| `-c 1` | número de núcleos |

Al partir, fastsimcoal2 muestra este aviso:

> [!NOTE]
> ```text
> WARNING: The [RULES] section is not supported (or read) since version 2.7.
> ```

Es inofensivo: nuestros `.est` tienen la sección `[RULES]` vacía, y el programa solo avisa que ya no la usa.

Mientras corre, vean en pantalla cómo va probando valores de NCUR y cómo mejora la verosimilitud en cada ciclo. Cuando termine:

```bash
ls Santiago_CONST/
cat Santiago_CONST/Santiago_CONST.bestlhoods
```

Deberían ver algo así (los números cambian en cada corrida):

> [!NOTE]
> ```text
> NCUR    MaxEstLhood     MaxObsLhood
> 475818  -6601865.011    -6519875.468
> ```

fastsimcoal2 creó una carpeta con el nombre del modelo. Los archivos más importantes:

- **`.bestlhoods`:** los mejores parámetros encontrados y su verosimilitud.
- **`_MAFpop0.txt`:** el SFS **esperado** con esos parámetros (lo pedimos con `OUTEXP`).
- **`.brent_lhoods`:** el historial de la búsqueda, ciclo a ciclo.

En el `.bestlhoods`:

- **NCUR:** está en copias haploides. Para Ne diploide, divídanlo por 2.
- **MaxEstLhood:** la verosimilitud del modelo con los mejores parámetros, en log₁₀. Mientras más cerca de cero (menos negativa), mejor.
- **MaxObsLhood:** la verosimilitud **máxima posible**, la que tendría un modelo que reprodujera el SFS observado exactamente. La distancia entre ambas dice cuánto le falta al modelo para explicar los datos.

### 3.2 ¿Por qué una sola corrida no basta?

El optimizador busca el máximo de verosimilitud partiendo de valores al azar dentro de los rangos del `.est`. Puede quedar atrapado en un **óptimo local**: una "colina" que no es la más alta. Por eso se corre muchas veces de forma independiente y se elige la mejor corrida. En investigación se usan **50–100 réplicas por modelo**; aquí haremos 10.

Hagan la prueba: corran otra vez exactamente el mismo comando en otra carpeta y comparen el MaxEstLhood:

```bash
cd ~/Day04_fsc/fsc_taller
mkdir -p prueba_CONST_2 && cd prueba_CONST_2
cp ../Santiago_CONST.tpl ../Santiago_CONST.est .
cp ../Santiago_MAFpop0.obs Santiago_CONST_MAFpop0.obs
fsc27 -t Santiago_CONST.tpl -e Santiago_CONST.est -m -n 1000 -L 10 -M -c 1
cd ..
cat prueba_CONST/Santiago_CONST/Santiago_CONST.bestlhoods prueba_CONST_2/Santiago_CONST/Santiago_CONST.bestlhoods
```

¿Dieron exactamente lo mismo? Con un solo parámetro (CONST) probablemente quedan muy cerca. En la prueba de este taller, las dos corridas dieron NCUR = 475.818 y 488.214. Con cinco parámetros (BOT1), las diferencias entre réplicas son mucho mayores.

Miren también la pantalla de la primera corrida: hay ciclos en que el NCUR no cambia, pero la verosimilitud sí (en nuestra prueba, de −6.601.865 a −6.608.173 con el mismo NCUR). Es porque la verosimilitud **no se calcula exactamente**: se estima simulando el SFS esperado, en este caso con solo 1.000 simulaciones. Por eso el MaxEstLhood también tiene ruido, y en investigación se usan muchas más simulaciones (`-n` de 100.000 o más) y se recalcula la verosimilitud de las mejores soluciones antes de comparar modelos.

### 3.3 Réplicas con un loop

Una réplica es exactamente lo que hicimos arriba, repetido en otra carpeta. Escribámoslo como un loop. Ahora usamos más simulaciones y ciclos (`-n 10000 -L 20`), así que cada corrida tarda más:

```bash
cd ~/Day04_fsc/fsc_taller
POP=Santiago
MODEL=BOT1

for i in 1 2 3 4 5; do
  REP=rep0$i
  mkdir -p ${POP}_${MODEL}_reps/$REP
  cd ${POP}_${MODEL}_reps/$REP
  cp ../../${POP}_${MODEL}.tpl ../../${POP}_${MODEL}.est .
  cp ../../${POP}_MAFpop0.obs ${POP}_${MODEL}_MAFpop0.obs
  fsc27 -t ${POP}_${MODEL}.tpl -e ${POP}_${MODEL}.est -m -n 10000 -L 20 -M -q -c 1
  cd ../..
done
```

La opción nueva, `-q`, solo hace que el programa imprima menos en pantalla. Córranlo: tarda menos de un minuto. Este loop corre las 5 réplicas **una después de la otra**. Con 5 réplicas no importa, pero con 100 réplicas, o con modelos más complejos que tardan horas cada uno, esperar a que terminen en fila no es viable. Eso lo resuelve la siguiente sección.

### 3.4 Escalar: las réplicas en paralelo con SLURM

En un clúster no tiene sentido esperar que las réplicas corran una tras otra: cada una puede ir a un núcleo distinto **al mismo tiempo**. Para eso usamos un **job array** de SLURM (día 1). Es el mismo loop, pero cada vuelta es un trabajo independiente.

```bash
cd ~/Day04_fsc/fsc_taller
cp $S/lanzar_fsc.sh .
cat lanzar_fsc.sh
```

No se salten este bloque: si el script no está en la carpeta, `sbatch` responderá `Unable to open file lanzar_fsc.sh`.

Lean el script con calma. Las líneas que empiezan con `#SBATCH` le piden recursos a SLURM:

| Línea | Significado |
|---|---|
| `#SBATCH -J fsc_taller` | nombre del trabajo (aparece en `squeue`) |
| `#SBATCH -p mi100` | partición (cola) donde corre |
| `#SBATCH --reservation=mi100_genom` | reserva del curso dentro de esa partición |
| `#SBATCH -c 1` / `--mem=2G` / `-t 02:00:00` | 1 núcleo, 2 GB de memoria y máximo 2 horas **por réplica** |
| `#SBATCH --array=1-10` | crea 10 trabajos (10 réplicas); cada uno recibe su número en `$SLURM_ARRAY_TASK_ID` |
| `#SBATCH -o logs/...` | dónde guardar lo que cada réplica imprime en pantalla |

El resto es **exactamente el cuerpo del loop**: crea la carpeta `repNN` con el número de la réplica, copia los archivos y corre `fsc27`.

Lancen los cuatro modelos (dos modelos × dos poblaciones):

```bash
cd ~/Day04_fsc/fsc_taller
sbatch lanzar_fsc.sh Santiago CONST
sbatch lanzar_fsc.sh Santiago BOT1
sbatch lanzar_fsc.sh Brasil CONST
sbatch lanzar_fsc.sh Brasil BOT1
squeue -u $USER            # ver el avance
```

Las 40 réplicas (2 poblaciones × 2 modelos × 10) se reparten entre los núcleos del clúster. Con estos datos cada réplica tarda entre 10 y 20 segundos, así que es probable que `squeue` ya no muestre nada cuando lo corran: **no es un error**, es que ya terminaron. Compruébenlo:

```bash
cd ~/Day04_fsc/fsc_taller
sacct -u $USER --starttime today --format=JobID,State,Elapsed,ExitCode | grep -v '\.' | tail -n 20
ls logs/ | wc -l                 # 40 archivos, uno por réplica
ls Santiago_BOT1_reps/           # rep01 ... rep10
```

Todas las réplicas deberían decir `COMPLETED` con `ExitCode 0:0`. Lo que cada réplica imprimió queda en `logs/`. En un análisis real, con más simulaciones y ciclos, cada réplica puede tardar horas, y ahí `squeue` sí sirve para ver cuántas quedan.

⏳ Si algo falla, o si el clúster está muy ocupado y no terminan, hay resultados de respaldo:

```bash
# SOLO si sus réplicas no terminaron:
# cp -r ../Data/respaldo/*_reps .
```

## 4. Resultados

### 4.1 Elegir la mejor réplica

Primero, juntemos el MaxEstLhood de las 10 réplicas de un modelo. Cada `.bestlhoods` tiene dos líneas (encabezado y valores); buscamos la columna `MaxEstLhood` por su nombre:

```bash
cd ~/Day04_fsc/fsc_taller
POP=Santiago; MODEL=BOT1
for f in ${POP}_${MODEL}_reps/rep*/${POP}_${MODEL}/${POP}_${MODEL}.bestlhoods; do
  awk -v f=$f 'NR==1{for(i=1;i<=NF;i++) if($i=="MaxEstLhood") c=i} NR==2{print f, $c}' $f
done | sort -k2,2gr
```

Deberían ver algo así (sus números serán otros):

> [!NOTE]
> ```text
> Santiago_BOT1_reps/rep06/Santiago_BOT1/Santiago_BOT1.bestlhoods -6575149.438
> Santiago_BOT1_reps/rep09/Santiago_BOT1/Santiago_BOT1.bestlhoods -6582590.740
> Santiago_BOT1_reps/rep01/Santiago_BOT1/Santiago_BOT1.bestlhoods -6583991.403
> ...
> Santiago_BOT1_reps/rep07/Santiago_BOT1/Santiago_BOT1.bestlhoods -6593697.983
> ```

La primera línea es la mejor réplica (la verosimilitud menos negativa).

**¿Cuánto varían entre sí? Si hubieran corrido solo una réplica, ¿habrían dado con la mejor?**

<details>
<summary><b>Ver respuesta</b></summary>

En el ejemplo, la mejor y la peor réplica difieren en unas **18.500 unidades de log₁₀L** (−6.575.149 frente a −6.593.698), y solo una de las diez llegó al mejor valor. Con una sola réplica lo más probable es quedarse en un óptimo local, con parámetros distintos. Por eso en un análisis real se corren 50 a 100 réplicas por modelo y se usa la mejor.

</details>


Repitan para `MODEL=CONST`, y después para Brasil.

### 4.2 Comparar modelos con AIC

Un modelo con más parámetros casi siempre ajusta mejor, solo porque tiene más libertad. El **AIC** (*Akaike Information Criterion*) premia el ajuste y castiga la complejidad:

$$
AIC = 2k - 2\ln(L)
$$

- **k:** número de parámetros estimados (las líneas de `[PARAMETERS]` del `.est`). CONST tiene 1; BOT1 tiene 5.
- **ln(L):** logaritmo **natural** de la verosimilitud.

**Trampa frecuente:** fastsimcoal2 reporta log₁₀(L), no ln(L). Hay que convertir multiplicando por ln(10) ≈ 2,3026.

Calculemos a mano. Reemplacen los valores por la mejor réplica de cada modelo:

```bash
# Ejemplo: copien aquí sus mejores MaxEstLhood
L_CONST=-1234567.8     # mejor log10(L) de CONST
L_BOT1=-1234000.1      # mejor log10(L) de BOT1

awk -v l=$L_CONST 'BEGIN{printf "AIC CONST = %.1f\n", 2*1 - 2*l*log(10)}'
awk -v l=$L_BOT1  'BEGIN{printf "AIC BOT1  = %.1f\n", 2*5 - 2*l*log(10)}'
```

El modelo con **menor AIC** es el preferido. La diferencia (ΔAIC) indica cuánto: por convención, ΔAIC > 10 es evidencia fuerte a favor del mejor modelo.

**Preguntas** (piénsenlas antes de abrir la respuesta):

**1. ¿Qué modelo gana en Santiago? ¿Y en Brasil? ¿Por cuánto?**

<details>
<summary><b>Ver respuesta</b></summary>

**BOT1 gana en las dos.** En la prueba del taller, por un ΔAIC de ~124.000 en Santiago y ~79.000 en Brasil, muy por encima del umbral de 10. Pero lean el recuadro de abajo: esas cifras están infladas por el ligamiento entre sitios, y sirven para ordenar modelos, no para medir cuánto mejor es uno.

</details>

**2. Comparen NBOT y TBOT de la mejor réplica de BOT1 entre Santiago y Brasil. ¿Cuál tuvo el cuello de botella más severo? ¿Cuál más reciente? (Los tamaños son copias haploides, y el tiempo en años es TBOT × 0,5.)**

<details>
<summary><b>Ver respuesta</b></summary>

Depende de su corrida. Para compararlos: dividan NBOT por 2 para tener individuos diploides, y multipliquen TBOT por 0,5 para tener años. Un cuello es más **severo** cuanto más chico es NBOT y más generaciones dura (la intensidad es aproximadamente la duración dividida por el tamaño). Antes de interpretar la diferencia, miren si las réplicas buenas de cada población coinciden: si los valores saltan mucho entre réplicas con verosimilitud parecida, la diferencia entre poblaciones no es confiable.

</details>

**3. La rata llegó a Sudamérica hace unos 500 años (~1.000 generaciones). ¿El cuello de botella que encontraron calza con esa fecha? Si es mucho más antiguo, ¿qué evento podría estar capturando el modelo?**

<details>
<summary><b>Ver respuesta</b></summary>

No calza: el cuello cae hace miles de años. Lo más probable es que el modelo capture la historia de la **población fuente** (la expansión de la rata con la agricultura y el comercio en Asia y Europa), no la colonización. La sección 4.6 explica por qué y lo pone a prueba.

</details>

**4. Santiago y Brasil tienen orígenes distintos. Si los parámetros de las dos poblaciones salen casi iguales, ¿es biología o el modelo no tiene información para distinguirlas?**

<details>
<summary><b>Ver respuesta</b></summary>

Probablemente las dos cosas a la vez. Con 14 copias, casi todo el árbol genealógico, y por lo tanto el SFS, se formó mucho antes de la llegada a Sudamérica, en una historia que ambas poblaciones **comparten** porque vienen de la misma especie fuente. El SFS de cada población por separado tiene muy poca información sobre los últimos 500 años. Para distinguir sus fundaciones hace falta el SFS **conjunto** de las dos.

</details>


> **Cuidado con el AIC.** Los SNPs de un genoma están ligados, así que la verosimilitud es **compuesta**: trata como independientes sitios que no lo son, y eso infla las diferencias. En la prueba de este taller, BOT1 le ganó a CONST por un ΔAIC de ~124.000 en Santiago y ~79.000 en Brasil, muy por encima del umbral convencional de 10. Esas cifras no significan que BOT1 sea "124.000 veces mejor": el AIC sirve para **ordenar** modelos, pero no es una prueba exacta. Para intervalos de confianza se usa **bootstrap por bloques**: remuestrear bloques del genoma, rehacer el SFS y re-estimar los parámetros.
>
> Comparen también **MaxEstLhood** con **MaxObsLhood**. Si la distancia es grande, el mejor modelo ganó, pero sigue lejos de explicar los datos.

### 4.3 Lo mismo, con un script

Con 2 modelos y 10 réplicas se puede hacer a mano. Con 12 modelos y 100 réplicas por modelo (como en un análisis real), conviene un script que haga exactamente los pasos 4.1 y 4.2:

```bash
cd ~/Day04_fsc/fsc_taller
python $S/resumen_fsc.py Santiago CONST BOT1
python $S/resumen_fsc.py Brasil CONST BOT1
```

Deberían ver algo así para Santiago:

> [!NOTE]
> ```text
> modelo    k  réplicas    mejor log10L             AIC      ΔAIC    peso
> BOT1      5        10      -6575149.4      30279692.2       0.0   1.000
> CONST     1        10      -6602073.0      30403671.6  123979.4   0.000
> ```

Comprueben que da los mismos AIC que calcularon a mano. El script, además, calcula los **pesos de Akaike** (la probabilidad relativa de cada modelo) y copia la mejor réplica de cada modelo a `Santiago_CONST/`, `Santiago_BOT1/`, etc., que es lo que usaremos para graficar. Ábranlo con `cat $S/resumen_fsc.py`: está comentado.

### 4.4 Visualización gráfica

Ver tablas de números es poco intuitivo. Usamos el script `plot_best_blocks_gg.R`, que lee los parámetros y dibuja los cambios de tamaño poblacional en el tiempo. Necesita una tabla con la población y el modelo; la columna `best_model` debe coincidir exactamente con el nombre de la carpeta de resultados:

```bash
cd ~/Day04_fsc/fsc_taller
cat <<EOL > modelos_a_graficar.csv
pop,best_model
Santiago,CONST
Santiago,BOT1
Brasil,CONST
Brasil,BOT1
EOL

# Argumentos: tabla, tiempo generacional (0.5 años), carpeta de salida
Rscript $S/plot_best_blocks_gg.R modelos_a_graficar.csv 0.5 esquemas
ls esquemas/
```

Si R termina con `There were 12 warnings`, revisen que estén los ocho archivos en `esquemas/`: los avisos son de ggplot y no impiden los gráficos.

Abran los PNG en VS Code. En cada esquema:
- El **ancho** de cada bloque es proporcional a log₁₀(Ne) y la etiqueta muestra el Ne diploide.
- Las **líneas punteadas** marcan los eventos en años antes del presente.
- En BOT1, el **cuello** (el bloque angosto) es el efecto fundador.

### 4.5 ¿El modelo ajusta los datos?

Un buen AIC no basta: el mejor modelo podría ser solo "el menos malo". Comparamos el SFS esperado (`OUTEXP`) con el observado:

```bash
cd ~/Day04_fsc/fsc_taller
cat <<'EOL' > ajuste.R
suppressPackageStartupMessages(library(ggplot2)); options(bitmapType = "cairo")
args <- commandArgs(trailingOnly = TRUE); pop <- args[1]
lee <- function(f) as.numeric(strsplit(readLines(f)[3], "\\s+")[[1]])
obs <- lee(paste0(pop, "_MAFpop0.obs"))
d <- data.frame(clase = 1:7, prop = obs[2:8] / sum(obs[2:8]), SFS = "Observado")
i <- 1:7; neutro <- ifelse(i < 7, 1/i + 1/(14 - i), 1/i)
d <- rbind(d, data.frame(clase = i, prop = neutro / sum(neutro), SFS = "Neutral en equilibrio"))
for (m in c("CONST", "BOT1")) {
  f <- Sys.glob(sprintf("%s_%s/%s_%s_MAFpop0.txt", pop, m, pop, m))
  if (!length(f)) next
  e <- as.numeric(strsplit(readLines(f[1])[2], "\\s+")[[1]]); e <- e[is.finite(e)]
  d <- rbind(d, data.frame(clase = 1:7, prop = e[2:8] / sum(e[2:8]), SFS = paste("Esperado", m)))
}
p <- ggplot(d, aes(factor(clase), prop, fill = SFS)) + geom_col(position = "dodge") +
  labs(x = "Copias del alelo menor (de 14)", y = "Proporción de sitios polimórficos",
       title = paste("Ajuste del SFS –", pop)) + theme_minimal(base_size = 13)
ggsave(paste0("Ajuste_SFS_", pop, ".png"), p, width = 8, height = 5, bg = "white")
cat("Listo:", paste0("Ajuste_SFS_", pop, ".png"), "\n")
EOL
Rscript ajuste.R Santiago
Rscript ajuste.R Brasil
```

**Preguntas** (piénsenlas antes de abrir la respuesta):

**1. ¿Qué clase del SFS ajusta peor cada modelo?**

<details>
<summary><b>Ver respuesta</b></summary>

Miren la clase 1 (singletons). CONST espera la proporción del neutral en equilibrio (~0,34) y el observado de Santiago está en ~0,55: es donde más falla. BOT1 la acerca, porque una población que creció produce más variantes raras, pero puede pagar el costo en otras clases. Comparen las barras clase por clase.

</details>

**2. Santiago tiene un exceso fuerte de singletons. ¿Lo captura el cuello de botella simple, o haría falta un modelo con expansión reciente después de la fundación?**

<details>
<summary><b>Ver respuesta</b></summary>

El cuello simple lo captura solo en parte, y lo hace poniendo el cambio de tamaño muy atrás en el tiempo. Un modelo con **crecimiento** después de la fundación produce singletons de forma más natural. Pero hay que separar dos fuentes: parte de los singletons, a baja cobertura, son errores de secuenciación. Repetir el ajuste con `--nosingleton` (sin la clase 1) muestra cuánto del resultado depende de ellos.

</details>

**3. Si tuvieran que proponer un tercer modelo para Santiago, ¿qué eventos tendría?**

<details>
<summary><b>Ver respuesta</b></summary>

Uno que separe las dos historias que BOT1 mezcla: (1) un cambio de tamaño **antiguo** en la población fuente, y (2) una **fundación colonial** (hace ~500 años), con un cuello y un crecimiento exponencial hasta hoy. Es BOT1 y BOTCOL en un mismo modelo. Lo ideal es plantearlo con dos poblaciones a la vez, porque la fundación se ve mejor en lo que comparten que en cada una por separado.

</details>


### 4.6 ¿Por qué el cuello cae hace miles de años y no en la colonia?

En los esquemas, el cuello de botella de BOT1 aparece hace varios miles de años, no hace ~500. Si revisan los parámetros, además, NCUR suele salir bastante mayor que NANC, y TBOT a veces se sale del rango del `.est`. Es contraintuitivo, pero tiene explicación, y es probablemente la lección más importante del práctico.

**1. Catorce copias casi no tienen información sobre los últimos 500 años.** En el coalescente el tiempo se mide en unidades de Ne. Con Ne ≈ 190.000 diploides, dos copias tardan en promedio unas 2Ne ≈ 380.000 generaciones en encontrar su ancestro común, y la muestra completa, cerca de 4Ne ≈ 760.000. Las ~1.000 generaciones desde la llegada de la rata son una fracción mínima de ese árbol: casi toda la genealogía de la muestra, y por lo tanto casi todo el SFS, se formó mucho antes de la colonia.

**2. El SFS no mide el tamaño del cuello, sino su intensidad**, que es aproximadamente la duración dividida por el tamaño durante el cuello. Una fundación con muchas ratas, por pocas generaciones, seguida de un crecimiento explosivo y de llegadas repetidas en barcos, apenas pierde diversidad. Es coherente con lo que vieron ayer: no hay ROH largos.

**3. El modelo usa el "cuello" para lo que sí puede ver.** El SFS de Santiago tiene exceso de singletons, y la única forma que tiene BOT1 de producirlos es pasar de una población ancestral pequeña a una actual grande. El optimizador pone ese cambio donde mejor ajusta la forma del espectro, y eso cae hace miles de años. Lo más probable es que capture la historia de la población **fuente** (por ejemplo, la expansión de la rata junto con la agricultura y el comercio en Asia y Europa), no la colonización. Que el modelo se llame "cuello de botella de la invasión" no obliga al optimizador a ponerlo en la invasión.

**Pongámoslo a prueba.** El modelo `BOTCOL` obliga a la fundación a caer en la época colonial (entre 700 y 1.066 generaciones, o sea, entre 1492 y ~1675) y deja que la población crezca de forma exponencial desde la fundación hasta hoy. Tiene los mismos cinco parámetros que BOT1, así que sus verosimilitudes se comparan directamente:

```bash
cd ~/Day04_fsc/fsc_taller
for POP in Santiago Brasil; do
cat <<'EOL' > ${POP}_BOTCOL.est
// Priors and rules file
[PARAMETERS]
//#isInt? #name #dist.#min #max
1 NANC logunif 10000 2000000 output
1 NCUR logunif 10000 2000000 output
1 NBOT logunif 10 100000 output
1 TBOT unif 700 1066 output bounded
1 LBOT unif 1 20 output bounded

[RULES]

[COMPLEX PARAMETERS]
0 TEND = TBOT + LBOT output
0 RESANC = NANC / NBOT hide
0 RATIO = NBOT / NCUR hide
0 GR = log(RATIO) / TBOT output
EOL

cat <<'EOL' > ${POP}_BOTCOL.tpl
//Number of population samples (demes)
1
//Population effective sizes (number of genes)
NCUR
//Sample sizes
14
//Growth rates : negative growth implies population expansion
GR
//Number of migration matrices
0
//historical event: time, source, sink, migrants, new size, new growth rate, migr. matrix
2 historical event
TBOT 0 0 0 1 0 0
TEND 0 0 0 RESANC 0 0
//Number of independent loci [chromosome]
1 0
//Per chromosome: Number of contiguous linkage Block
1
//per Block: data type, num loci, rec. rate and mut rate + optional parameters
FREQ 1 0 2.96e-9 OUTEXP
EOL
done
sbatch lanzar_fsc.sh Santiago BOTCOL
sbatch lanzar_fsc.sh Brasil BOTCOL
```

Qué hay de nuevo:
- **`GR`, la tasa de crecimiento**, se calcula para que la población pase de NBOT en la fundación a NCUR hoy. Es negativa porque fastsimcoal2 lee el tiempo hacia el pasado: hacia atrás, la población se achica.
- **En `TBOT`** el evento ya no cambia el tamaño (factor `1`, porque el crecimiento ya llevó a la población a NBOT) y detiene el crecimiento (`0`).
- **`bounded`** obliga al optimizador a quedarse dentro del rango. Sin esa palabra, TBOT se escaparía hacia el pasado, como pasó con BOT1.

Cuando terminen (unos segundos), comparen la mejor réplica de cada modelo:

```bash
cd ~/Day04_fsc/fsc_taller
for POP in Santiago Brasil; do for MODEL in CONST BOT1 BOTCOL; do
  for f in ${POP}_${MODEL}_reps/rep*/${POP}_${MODEL}/${POP}_${MODEL}.bestlhoods; do
    awk -v f=$f 'NR==1{for(i=1;i<=NF;i++) if($i=="MaxEstLhood") c=i} NR==2{print f, $c}' $f
  done | sort -k2,2gr | head -1
done; done
```

En la prueba de este taller:

> [!NOTE]
> ```text
> Población   CONST          BOT1           BOTCOL
> Santiago    -6.602.073     -6.575.149     -6.599.530
> Brasil      -7.144.326     -7.127.206     -7.144.342
> ```

BOTCOL y BOT1 tienen los mismos parámetros, así que el ΔAIC es 2 × ln(10) × la diferencia de log₁₀L: ~112.000 a favor de BOT1 en Santiago y ~79.000 en Brasil. Obligado a ser colonial, el cuello **ajusta casi igual que una población constante**: en Brasil, BOTCOL queda incluso un poco por debajo de CONST. Con el SFS de una sola población, los datos prefieren el evento antiguo y no "ven" la fundación colonial.

Dos cuidados al interpretarlo:
- `bounded` hace que la búsqueda converja peor, así que con 10 réplicas cortas BOTCOL puede estar algo subestimado. Aun así, la diferencia es enorme.
- Los singletons, que a baja cobertura incluyen errores de secuenciación, empujan al modelo hacia un tamaño actual grande y un cambio antiguo. Se puede repetir el análisis excluyéndolos: fastsimcoal2 tiene la opción `--nosingleton`.

> **Entonces, ¿cómo se fecha una invasión?** No con una población a la vez. Lo que deja huella fuerte de una colonización no es la pérdida de diversidad dentro de cada población, sino **lo que las poblaciones comparten y lo que no**. Por eso se usan modelos con dos o más poblaciones a la vez, con el SFS conjunto (`_jointMAFpop1_0.obs`): si dos poblaciones se separaron hace 500 años, comparten casi toda su variación; si se fundaron por separado desde orígenes distintos, cada una tiene variación propia. Con pares se pregunta si dos poblaciones comparten fundador o se fundaron por separado; con tríos, en qué orden se fundaron y si alguna es una mezcla de otras. El **orden relativo** de las fundaciones es lo más robusto; las fechas absolutas siguen dependiendo de μ y del tiempo generacional, y se reportan con intervalos de bootstrap. Un modelo con todas las poblaciones a la vez rara vez es viable: se triangula con pares y tríos.

**Preguntas** (piénsenlas antes de abrir la respuesta):

**1. ¿Cuántas unidades de log₁₀L pierde BOTCOL frente a BOT1 en su corrida? ¿Y frente a CONST?**

<details>
<summary><b>Ver respuesta</b></summary>

En la prueba del taller: en Santiago, BOTCOL pierde ~24.400 unidades frente a BOT1 y le gana a CONST por ~2.500. En Brasil pierde ~17.100 frente a BOT1 y queda ~16 unidades **por debajo** de CONST. Sus números serán parecidos en orden de magnitud.

</details>

**2. Si BOTCOL ajusta casi igual que CONST, ¿qué dice eso sobre la información que tiene el SFS de una población acerca de la colonización?**

<details>
<summary><b>Ver respuesta</b></summary>

Que casi no tiene. Forzar un cuello colonial apenas cambia el ajuste respecto de no tener ningún evento: el SFS de 14 copias de una sola población no "ve" lo que pasó hace 500 años. No es que la colonización no haya ocurrido; es que **esta** fuente de datos no la registra. Es una lección general: la ausencia de señal en un método no es evidencia de ausencia del evento.

</details>

**3. Si quisieran probar si Santiago y Brasil comparten fundador, ¿qué esperarían ver en su SFS conjunto si lo comparten? ¿Y si se fundaron por separado?**

<details>
<summary><b>Ver respuesta</b></summary>

**Si comparten fundador** (se separaron hace ~500 años): casi toda la variación sería compartida. En el SFS conjunto, los sitios caerían cerca de la diagonal (frecuencias parecidas en las dos poblaciones), con pocas variantes privadas.

**Si se fundaron por separado**, desde orígenes distintos: más variantes **privadas** de cada población (sitios variables en una y fijos en la otra, en los bordes del SFS conjunto) y frecuencias más distintas entre ellas.

</details>


> **Importante para el día 5:** el archivo `Santiago_BOT1/Santiago_BOT1.bestlhoods` lo usaremos mañana para simular datos neutrales y calibrar los umbrales de selección. **No lo borren.** Asegúrense de haber corrido `resumen_fsc.py` (sección 4.3) antes de terminar hoy: es el que crea esa carpeta.

**Referencias:** Excoffier et al. 2013 (*PLoS Genet*, fastsimcoal2); Excoffier et al. 2021 (*Bioinformatics*, fastsimcoal2 v2.7); Korneliussen et al. 2014 (*BMC Bioinformatics*, ANGSD); Yu et al. 2022 (*Nat Commun*); Deinum et al. 2015 (*Mol Biol Evol*).
