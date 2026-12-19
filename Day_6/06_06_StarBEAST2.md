# Árbol de especies y tiempos de divergencia con StarBEAST2

En la clase teórica vimos que **un árbol de genes no es lo mismo que un árbol de especies**. Cada gen hereda su propia historia y la retención de polimorfismo ancestral (ILS) puede hacer que dos genes "cuenten" historias distintas. El coalescente multiespecie (MSC) resuelve esto estimando **a la vez** los árboles de cada gen y el árbol de especies que los contiene.

En este taller usaremos **StarBEAST2** (paquete de BEAST 2) con datos reales de caracoles *Heleobia* del Salar de Atacama ([Valladares et al. 2022, *Frontiers in Ecology and Evolution*](https://doi.org/10.3389/fevo.2022.869626)).

**Pregunta biológica:** ¿cómo se relacionan las poblaciones de *Heleobia* de los distintos sistemas hidrológicos del salar y hace cuánto se separaron?

### 1. Los datos

| | |
|---|---|
| Individuos | 41: 5 por cada uno de 8 sistemas + 1 *Heleobia australis* (grupo externo) |
| "Especies" en el modelo | 9: Chaxa, Puilar, Tebenquiche, Tilopozo, Quelana, Salada, Brava, Punta y *H. australis* |
| Genes mitocondriales | 12S (406 pb), 16S (508 pb), COI (677 pb) |
| Genes nucleares | H3 (348 pb), ITS1 (429 pb), ITS2 (469 pb) |
| Datos faltantes | Algunos individuos no tienen secuencia para H3 (15), ITS1 (10) o ITS2 (10); *H. australis* no tiene 12S. StarBEAST2 los trata como `?` sin problema. |

Los códigos de los individuos indican su sistema: `CX` Chaxa, `PL` Puilar, `TQ` Tebenquiche, `TP` Tilopozo, `AQ` Quelana, `SA` Salada, `LB` Laguna Brava, `LP` Laguna Punta.

### 1.1 Preparación

Copiemos el XML y el script a nuestra cuenta (esto se puede hacer en el *login*):

```bash
mkdir -p /home/courses/${USER}/Day06
mkdir -p /home/courses/${USER}/Day06/StarBEAST2 /home/courses/${USER}/Day06/scripts
cp /home/courses/student24/Day06/StarBEAST2/Heleobia_SB2_2m-Y-ST.xml /home/courses/${USER}/Day06/StarBEAST2/
cp /home/courses/student24/Day06/scripts/starbeast2_heleobia.sbatch /home/courses/${USER}/Day06/scripts/
ls /home/courses/${USER}/Day06/StarBEAST2 /home/courses/${USER}/Day06/scripts
grep "beast_packages" /home/courses/${USER}/Day06/scripts/starbeast2_heleobia.sbatch
```

Deberían ver `Heleobia_SB2_2m-Y-ST.xml` y `starbeast2_heleobia.sbatch`. El `grep` debe mostrar dos líneas con `/home/courses/student24/software/beast_packages`.

**No instalaremos nada.** BEAST 2.7.7 (con su propio Java) y los paquetes StarBEAST2 1.0.0 y bModelTest 1.3.3 ya están instalados en la cuenta `student24`, y el script los llama por su ruta completa.

<details>
<summary><strong>Plan B: copiar los resultados completos del taller desde <code>student24</code></strong></summary>

Si algo falla (el clúster está lento, el trabajo se cancela o no alcanza a terminar), copien la corrida completa y sigan desde la sección 4:

```bash
mkdir -p /home/courses/${USER}/Day06
cp -r /home/courses/student24/Day06_Backup/StarBEAST2_OK /home/courses/${USER}/Day06/
ls /home/courses/${USER}/Day06/StarBEAST2_OK
```

La carpeta `StarBEAST2_OK` contiene una corrida **más larga, de 10 millones de generaciones**, con el mismo modelo: `starbeast.log`, los archivos `.trees` (árbol de especies y árboles de genes), `resumen_ESS.txt` y `species_MCC.tree`. Sirve también para comparar con su corrida corta. Desde la sección 4, cambien `StarBEAST2` por `StarBEAST2_OK` en las rutas.

</details>

<details>
<summary><strong>Cómo se instaló BEAST 2 (referencia, no lo ejecuten durante el curso)</strong></summary>

BEAST 2 se descargó desde [su página de GitHub](https://github.com/CompEvol/beast2/releases) como archivo para Linux, que ya trae Java. Los paquetes se instalaron en una carpeta compartida con el gestor de paquetes de BEAST:

```bash
SW=/home/courses/student24/software
PKG=$SW/beast_packages
export JAVA_TOOL_OPTIONS="-Dbeast.user.package.dir=$PKG"
$SW/beast/bin/packagemanager -dir $PKG -add BEAST.base -version 2.7.8
$SW/beast/bin/packagemanager -dir $PKG -add BEAST.app -version 2.7.8
$SW/beast/bin/packagemanager -dir $PKG -add StarBEAST2 -version 1.0.0
$SW/beast/bin/packagemanager -dir $PKG -add bModelTest -version 1.3.3
```

La variable `JAVA_TOOL_OPTIONS` le dice a BEAST dónde buscar los paquetes. Por eso aparece en el script y BEAST la anuncia al partir con el mensaje `Picked up JAVA_TOOL_OPTIONS`, que es normal. Ojo: en el repositorio el paquete se llama `StarBEAST2`, con mayúsculas.

</details>

### 2. El archivo XML

BEAST no tiene un "comando" con opciones: todo el análisis (datos, modelos, priors, operadores y largo de la cadena) va dentro de un archivo XML. Ese archivo se arma en **BEAUti**, la interfaz gráfica de BEAST, con la plantilla *StarBeast2*. El docente mostrará cómo se armó; aquí resumimos las decisiones:

| Pestaña de BEAUti | Elección | Por qué |
|---|---|---|
| Partitions | 6 genes; **un árbol para los 3 mitocondriales** (`mtTree`) y **uno para los 3 nucleares** (`ncTree`) | El ADN mitocondrial se hereda como una sola unidad sin recombinación: 12S, 16S y COI comparten una misma genealogía. Los genes nucleares aquí se tratan como un segundo locus. |
| Taxon sets | 41 individuos asignados a 9 "especies" | El MSC necesita saber qué individuos pertenecen a cada linaje. |
| Gene ploidy | 0,5 para `mtTree`; 2 para `ncTree` | El ADN mitocondrial es haploide y se hereda por la madre: su tamaño efectivo es ¼ del nuclear. |
| Site model | bModelTest en cada gen | Promedia sobre modelos de sustitución en vez de elegir uno a priori. |
| Clock model | Reloj estricto. **COI fijo en 0,017** sustituciones/sitio/millón de años **por linaje** ([Wilke et al. 2009](https://doi.org/10.4003/006.027.0203)); los otros 5 genes estiman su tasa | Fijar una tasa calibra el árbol en millones de años; el resto de las tasas se estima en relación a COI. |
| Priors | Yule para el árbol de especies; 1/X para el tamaño poblacional medio (`popMean`); LogNormal (media 1, S = 1) para las tasas estimadas | Son los mismos priors del trabajo original. |
| MCMC | 2 millones de generaciones; parámetros y árboles de genes cada 200, árbol de especies cada 2.000 | La corrida publicada usó 100 millones; aquí la acortamos mucho para que termine en la clase. No esperamos convergencia: el objetivo es aprender el flujo de trabajo. |

Comprobemos algunas de estas decisiones directamente en el XML:

```bash
cd /home/courses/${USER}/Day06/StarBEAST2
grep -c "<sequence " Heleobia_SB2_2m-Y-ST.xml
grep -o 'chainLength="[0-9]*"' Heleobia_SB2_2m-Y-ST.xml
grep -o 'ploidy="[0-9.]*"' Heleobia_SB2_2m-Y-ST.xml
grep 'name="clock.rate">0.017' Heleobia_SB2_2m-Y-ST.xml
grep -o 'required="[^"]*"' Heleobia_SB2_2m-Y-ST.xml
```

Deberían ver 246 secuencias (41 individuos × 6 genes), el largo de 2 millones, la ploidía 0,5 del árbol mitocondrial (el nuclear usa el valor por defecto, 2), la tasa fija de COI y los paquetes que exige el archivo.

**Para discutir:**
- En el trabajo original, 12S, 16S y COI tenían **árboles de genes separados**. ¿Qué supone eso sobre la herencia del ADN mitocondrial? ¿Por qué aquí los unimos en un solo árbol?
- Fijamos la tasa de COI en 0,017 por linaje. Si la tasa publicada fuera una divergencia **entre dos linajes** (par a par), ¿cómo cambiarían los tiempos estimados?
- ¿Qué pasaría con las edades de los nodos si no fijamos ninguna tasa?

### 3. Correr StarBEAST2

Lancemos el trabajo **desde la carpeta que contiene el XML** (los resultados quedan ahí):

```bash
cd /home/courses/${USER}/Day06/StarBEAST2
sbatch /home/courses/${USER}/Day06/scripts/starbeast2_heleobia.sbatch
squeue -a --me
```

El script pide 2 CPU y 6 GB de RAM en la reserva del curso. Mientras corre, BEAST escribe su avance en el archivo `starbeast2_<JOBID>.out` cada 10.000 generaciones:

```bash
tail -n 5 starbeast2_*.out
```

Las columnas son: generación, `posterior`, el **ESS** del posterior (se va actualizando), `likelihood`, `prior` y la velocidad (tiempo por millón de muestras). Con 2 CPU, los 2 millones deberían tardar alrededor de 5 minutos. Al terminar, el mismo script resume la cadena (sección 4) y construye el árbol de consenso (sección 5).

<details>
<summary><strong>Si necesitan cancelar el trabajo</strong></summary>

```bash
squeue -a --me
scancel <JOBID>
```

No usen `scancel -u $USER` si están dentro de un `srun`, porque cancela también esa sesión. Si cancelan, sigan con el Plan B de la sección 1.1.

</details>

### 4. ¿Convergió la cadena?

Al terminar, la carpeta debería contener (`ls -lh`):

- `starbeast.log`: los valores de todos los parámetros cada 200 generaciones (10.001 muestras).
- `species.trees`: el árbol de especies, muestreado cada 2.000 generaciones (1.001 árboles).
- `mtTree.trees` y `ncTree.trees`: los árboles de genes mitocondrial y nuclear, cada 200 generaciones.
- `resumen_ESS.txt`: el resumen del log que hizo **LogAnalyser**, descartando el primer 10 % como *burn-in*.
- `species_MCC.tree`: el árbol de consenso del árbol de especies.

Revisemos el resumen:

```bash
column -t resumen_ESS.txt | less -S
```

Para cada parámetro aparecen su media, el intervalo de credibilidad (`95%HPDlo` y `95%HPDup`) y el **ESS** (*effective sample size*): cuántas muestras realmente independientes tenemos. La regla práctica es **ESS > 200**.

```bash
awk 'NR>1 && $NF+0 < 200 {print $1, $NF}' resumen_ESS.txt
```

Este comando lista los parámetros con ESS menor que 200 (si su versión de LogAnalyser pone el ESS en otra columna, búsquenla en el encabezado).

**Para discutir:**
- ¿Qué parámetros tienen ESS bajo? ¿Son los de los modelos de sustitución, las tasas de los genes nucleares o los del árbol de especies?
- Con solo 2 millones de generaciones es esperable que muchos no lleguen a 200. Guardar una muestra cada 200 generaciones da muchas filas, pero muy parecidas entre sí: ¿por qué eso no aumenta el ESS?
- ¿Qué harían en un análisis para publicar? (Pista: correr más tiempo, combinar varias cadenas con LogCombiner, revisar los operadores.) Comparen su `resumen_ESS.txt` con el de la corrida de 10 millones en `/home/courses/student24/Day06_Backup/StarBEAST2_OK/`.

Para ver las trazas, descarguen `starbeast.log` a su computador y ábranlo en [**Tracer**](https://github.com/beast-dev/tracer/releases). Desde la terminal de **su computador** (no del clúster):

```bash
mkdir -p ~/Day06_StarBEAST2
cd ~/Day06_StarBEAST2
scp -P 4603 "TU_USUARIO@leftraru.nlhpc.cl:/home/courses/TU_USUARIO/Day06/StarBEAST2/starbeast.log" .
```

Cambien `TU_USUARIO` por su cuenta (por ejemplo, `student243`). En VS Code también pueden hacer clic derecho → *Download…*.

En Tracer, miren la traza del `posterior` y de `TreeHeight.Species`: ¿se ve como una "oruga peluda" estable o tiene tendencia?

### 5. El árbol de especies

TreeAnnotator ya resumió `species.trees` en `species_MCC.tree`: el **árbol de máxima credibilidad de clados** (MCC), con la probabilidad posterior de cada clado y la altura media de cada nodo con su intervalo HPD 95 %.

Descarguen los árboles a su computador:

```bash
cd ~/Day06_StarBEAST2
scp -P 4603 "TU_USUARIO@leftraru.nlhpc.cl:/home/courses/TU_USUARIO/Day06/StarBEAST2/*.trees" .
scp -P 4603 "TU_USUARIO@leftraru.nlhpc.cl:/home/courses/TU_USUARIO/Day06/StarBEAST2/species_MCC.tree" .
```

- Abran `species_MCC.tree` en [**FigTree**](https://github.com/rambaut/figtree/releases). Muestren las probabilidades posteriores (*Node Labels → posterior*) y las barras de edad (*Node Bars → height_95%_HPD*). El eje está en **millones de años**.
- Abran `species.trees` y los dos árboles de genes en **DensiTree** (viene con BEAST 2) para ver la incertidumbre: cada línea es un árbol muestreado.

**Para discutir:**
- ¿Qué sistemas quedan juntos con alta probabilidad posterior (> 0,95)? ¿Cuáles tienen relaciones inciertas?
- ¿Hace cuánto se diversificaron las poblaciones del salar? El trabajo original estimó la corona del salar en **~170 mil años (HPD 105–241 mil)**, con una cadena de 100 millones. ¿Su estimación se parece? ¿Qué diferencias podrían explicarlo (largo de la cadena, árbol mitocondrial unido, tasas de 12S y 16S estimadas)? El docente mostrará el `.log` de la corrida publicada.
- Comparen en DensiTree el árbol mitocondrial con el nuclear. ¿Dónde quedan La Brava y La Punta en cada uno? ¿Por qué un árbol de especies puede diferir de ambos?
- Tebenquiche y Tilopozo están a ~70 km pero suelen salir juntos en los árboles de secuencias, mientras que los microsatélites los separan. ¿Qué proceso del coalescente explica eso?

<details>
<summary><strong>Plan B: copiar solo los resultados de StarBEAST2 desde <code>student24</code></strong></summary>

```bash
mkdir -p /home/courses/${USER}/Day06
cp -r /home/courses/student24/Day06_Backup/StarBEAST2_OK /home/courses/${USER}/Day06/
ls /home/courses/${USER}/Day06/StarBEAST2_OK
```

Contiene `starbeast.log`, los `.trees`, `resumen_ESS.txt` y `species_MCC.tree` de una corrida más larga, de 10 millones de generaciones. Para descargarlos, cambien `StarBEAST2` por `StarBEAST2_OK` en los comandos `scp`.

</details>

<details>
<summary><strong>¿Y StarBEAST3?</strong></summary>

StarBEAST3 (Douglas et al. 2022) implementa el **mismo modelo** (coalescente multiespecie) con operadores más eficientes, por lo que converge más rápido en conjuntos de datos grandes. Requiere BEAST 2.7 y un XML armado con su propia plantilla en BEAUti. Con los mismos datos y priors, los resultados deberían ser comparables, aunque no idénticos, porque son cadenas MCMC distintas.

</details>
