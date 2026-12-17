# ROH y carga genética: versión exprés (10 minutos)

Esta es la versión corta del práctico [05_ROH.md](05_ROH.md). Un solo script hace todos los análisis; aquí miramos los resultados y sus conclusiones. El práctico completo explica cada paso, con preguntas y respuestas, para hacerlo con calma después.

## 1. La pregunta (2 min)

Una invasión empieza con pocos individuos. Si los fundadores son pocos, con el tiempo los padres de cada rata comparten ancestros, y sus hijos heredan **el mismo segmento de cromosoma por los dos lados**. Ese segmento sin heterocigotos es un **ROH** (*run of homozygosity*).

- **ROH largos** = ancestro común reciente (pocas generaciones para que la recombinación los corte).
- **ROH cortos** = ancestro común antiguo.
- **F_ROH** = fracción del genoma dentro de ROH. Es una medida directa de endogamia.

Y una consecuencia: los alelos **deletéreos** suelen ser raros y estar escondidos en heterocigosis (carga **enmascarada**). Dentro de un ROH quedan en homocigosis y se expresan (carga **realizada**).

## 2. Correr el script (1 min)

Lo enviamos a la cola con `sbatch`: el análisis corre en un **nodo de cómputo** de la partición del curso, no en el nodo de acceso. Desde el nodo de acceso solo se envía el trabajo y se miran los resultados:

```bash
sbatch /home/courses/student26/bin_taller/scripts/roh_express.sh
squeue -u $USER          # cuando desaparezca de la lista, terminó (unos minutos)
cat ~/Day03_ROH/Express/resumen.txt
```

> Si ya tienen abierta una sesión con `srun`, también pueden correrlo ahí con `bash` en vez de `sbatch` (las líneas `#SBATCH` se ignoran).

El script corre `bcftools roh` sobre las 26 ratas (cromosoma 9), calcula el F_ROH de cada individuo, cuenta la carga genética con la anotación de SnpEff y hace los gráficos. Todo queda en `~/Day03_ROH/Express/`.

## 3. Los resultados (6 min)

### 3.1 ¿Cuántos ROH y de qué largo?

Miren la primera tabla de `resumen.txt` y el gráfico `ROH_Stacked_Analysis.png`.

<details>
<summary><b>Qué buscar</b></summary>

¿Hay ROH de más de 1 Mb? En estos datos **no**. De unos 9.000 ROH, casi el 90 % mide menos de 100 kb, y el más largo llega a 765 kb. Solo Argentina y Madre de Dios tienen alguno entre 0,5 y 1 Mb (tres cada una). No hay señal de cruzamiento entre parientes en las últimas generaciones, sino de parentesco más antiguo, compatible con una fundación hace muchas generaciones seguida de poblaciones grandes.

</details>

### 3.2 ¿Qué población es más endogámica?

Miren el F_ROH promedio por población.

<details>
<summary><b>Qué buscar</b></summary>

**Madre de Dios** tiene más genoma dentro de ROH (F_ROH promedio 0,17), seguida de Argentina (0,16), Santiago (0,11) y Brasil (0,11). Es lo esperable en una población más aislada o fundada por menos individuos.

Miren también el rango: en Brasil, un individuo llega a 0,25 mientras el resto está cerca de 0,1. Una población con un individuo muy alejado tiene historias familiares distintas dentro de ella. Y ojo con Argentina: es la población con más cobertura (4–6×), y con genotipos llamados el F_ROH sube con la profundidad (sección 4 de esta página).

</details>

### 3.3 ¿Dónde está la carga genética?

Miren `Carga_por_poblacion.png` y la tabla de carga al final de `resumen.txt`.

<details>
<summary><b>Qué buscar</b></summary>

En todas las poblaciones, la carga **enmascarada** (~0,69–0,74) es mayor que la **realizada** (~0,42–0,45), y las cuatro poblaciones son muy parecidas entre sí. La razón: un alelo deletéreo de frecuencia q aparece en heterocigosis con probabilidad 2pq y en homocigosis con q². Con q = 0,05, eso es 0,095 contra 0,0025: **unas 38 veces más** en heterocigosis. La mayor parte de la carga está escondida, esperando que la endogamia la exponga.

</details>

### 3.4 ¿Los deletéreos homocigotos se concentran en los ROH?

Miren `Carga_en_ROH.png`: fracción de homocigotos dentro de ROH, deletéreos contra sinónimos.

<details>
<summary><b>Qué buscar</b></summary>

Si los deletéreos homocigotos cayeran en ROH más que los sinónimos, la endogamia sería la que los expone. En estos datos **no se concentran**: en Argentina y Madre de Dios la fracción es igual para los dos tipos (~0,30–0,32), y en Brasil (0,16 contra 0,23) y Santiago (0,21 contra 0,28) es incluso **menor** para los deletéreos.

Dos explicaciones posibles: **purga** (los individuos con deletéreos homocigotos dentro de ROH dejan menos descendencia, y esas combinaciones se eliminan) o un problema de **método** (el alelo "alternativo" no siempre es el derivado, y entonces hay homocigotos "deletéreos" comunes también fuera de los ROH). Con un cromosoma y 5 a 7 individuos por población no podemos distinguirlas.

</details>

## 4. La advertencia (1 min)

Estos genomas tienen **3 a 6 lecturas por sitio**. Con tan pocas, un heterocigoto puede leerse como homocigoto (alarga los ROH), y el programa de llamado agrega heterocigotos usando la frecuencia de la población (los corta). En estos datos, con genotipos llamados, **el F_ROH sube con la profundidad de cada individuo**: parte de la diferencia entre poblaciones puede ser técnica. Con baja cobertura, comparen poblaciones con un mismo método y desconfíen de los valores absolutos. Detalle en la sección 2 del [práctico completo](05_ROH.md).

## Para la casa

El [práctico completo](05_ROH.md) hace lo mismo paso a paso: cómo leer la salida de `bcftools roh`, cuánto tiempo representa un ROH según su largo, el caso de una región compartida en Madre de Dios y cómo se cuenta la carga a mano en un individuo.
