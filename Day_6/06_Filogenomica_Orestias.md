# Día 6 — Taller práctico: de 100 genes a un árbol de especies

**Pregunta del taller:** ¿cuál es la posición filogenética de *Orestias* dentro del orden Cyprinodontiformes, y cuántos genes están de acuerdo con esa respuesta?

Un solo trabajo de SLURM corre todos los análisis; mientras tanto, recorres los pasos y después interpretas los resultados.

| Paso | Qué se calcula | Programa |
|---|---|---|
| 0 | Lanzar el trabajo con todo el taller | `sbatch` |
| 1 | Revisar los alineamientos | bash |
| 2 | Un árbol por gen | RAxML |
| 3 | Árbol de especies (coalescente) | ASTRAL-III |
| 4 | Árbol con todos los genes concatenados | IQ-TREE |
| 5 | Medir la discordancia entre genes | ASTRAL-III (`-t 2`) + Python |
| 6 | Comparar los dos árboles y graficar | R (`ape`) |

---

## Antes de empezar: las ideas clave

**La escala de este taller.** No comparamos poblaciones ni especies hermanas: buscamos la posición de un **género** dentro de un **orden**, con linajes que se separaron hace decenas de millones de años. A esta escala, la pregunta es qué grupos son hermanos y qué tan bien resuelven los datos las ramas profundas del árbol.

**Árbol de genes ≠ árbol de especies.** Cada gen tiene su propia genealogía y, aun entre géneros y familias, no todos los genes cuentan la misma historia. A esta escala, las causas principales son:

- **Radiaciones rápidas antiguas:** cuando varios linajes se separaron en poco tiempo, las ramas internas del árbol son muy cortas. Los linajes no alcanzan a coalescer en esos intervalos y cada gen puede ordenarlos distinto (**separación incompleta de linajes, ILS**). Es lo que esperamos en las ramas profundas de Cyprinodontoidei: la mayoría de sus familias se originó entre el Eoceno medio y el Oligoceno temprano (Morales et al. 2024).
- **Error de estimación y error sistemático:** pesa más mientras más antiguo es el nodo. Hay genes con pocos sitios informativos, sitios **saturados** (tantos cambios que ya no guardan la historia), **atracción de ramas largas** (sobre todo en genes donde algunos linajes evolucionan mucho más rápido que otros) y genes **parálogos** tomados como ortólogos. Por eso usamos genes de copia única y revisamos la calidad de los datos.
- **Hibridación e introgresión antiguas:** son posibles, pero cuesta detectarlas entre linajes tan antiguos. En estos datos hay un caso reciente, *Poecilia formosa*, que aparece en el paso 5. El estudio de la introgresión entre especies cercanas es el tema del taller de Gabriela.

**Dos formas de llegar al árbol de especies:**

| | Concatenación | Coalescente multiespecies (MSC), método de resumen |
|---|---|---|
| Qué hace | Une todos los genes en una matriz e infiere **un** árbol | Infiere **un árbol por gen** y después los resume |
| Supone | Que todos los genes comparten la misma historia | Que los genes difieren, y que la causa es ILS |
| Ventaja | Suma la señal débil de muchos sitios | Es estadísticamente consistente cuando hay ILS |
| Riesgo | Puede dar soportes altos a un árbol equivocado | Depende de la calidad de los árboles de genes |
| En este taller | IQ-TREE | RAxML + ASTRAL-III |

**ASTRAL-III** (*Accurate Species TRee ALgorithm*) descompone cada árbol de genes en **cuartetos** (grupos de cuatro especies) y busca el árbol de especies que comparte más cuartetos con los árboles de genes. Recibe árboles sin raíz y, por eso, el árbol que entrega **tampoco tiene raíz**. No tiene interfaz gráfica: corre en Java, desde la línea de comandos.

---

## Los datos

Usaremos una parte de los datos de Morales et al. (2024), que reconstruyó la posición de *Orestias* con **902 genes ortólogos de copia única** (BUSCO) compartidos por **35 genomas**: 32 Cyprinodontiformes y 3 grupos externos.

Para que el taller sea rápido elegimos **100 genes**, mirando solo la calidad de los datos y **nunca** si el gen apoya o no el árbol publicado (elegirlos por eso sería un argumento circular):

| Filtro | Genes que quedan |
|---|---|
| Genes ortólogos del estudio | 902 |
| Largo entre 600 y 1.800 pb (RAxML corre rápido) | 532 |
| Todas las especies con al menos 80 % del alineamiento | 422 |
| Las cuatro *Orestias* difieren entre sí en 1 % o menos (más que eso sugiere un error) | 347 |
| Ninguna especie con una rama terminal anormalmente larga | 256 |
| Sorteo al azar (semilla 2026) | **100** |

En total son 107.651 pb por especie.

---

## Paso 0. Lanzar el taller completo

Todos los análisis corren en **un solo trabajo de SLURM**, que tarda unos 12 minutos. Lánzalo primero y, mientras corre, recorre los pasos 1 a 6 para entender qué está haciendo.

No tienes que instalar nada: el trabajo usa un ambiente conda ya preparado en la cuenta del equipo docente, con RAxML, ASTRAL, IQ-TREE, Python, R y el paquete `ape`.

Desde la terminal de VS Code (no hace falta pedir un nodo: `sbatch` manda el trabajo a la cola):

**1. Copia el script a tu carpeta de inicio** (solo la primera vez):

```bash
cd ~
cp /home/courses/student29/Day06/scripts/06_filogenomica.sbatch ~/
ls ~/06_filogenomica.sbatch
```

Cópialo en `~` y no dentro de `~/Day06`: el trabajo crea esa carpeta y copia ahí los datos.

**2. Lanza el trabajo y revisa su estado:**

```bash
cd ~
sbatch 06_filogenomica.sbatch
sacct -u $USER --format=JobID,JobName,State,Elapsed -S today
```

`RUNNING`: está corriendo. `PENDING`: espera recursos. `COMPLETED`: terminó. `FAILED`: revisa el archivo `filogenomica_<JobID>.err`.

**Qué hace el trabajo:**

1. Carga el ambiente `filogenomica` desde `/home/courses/student29/.conda/envs/`.
2. Si no tienes la carpeta `~/Day06`, la copia a tu cuenta.
3. Corre los pasos 1 a 6, uno tras otro, y guarda todo en `~/Day06/Resultados_Estudiante`.
4. Escribe lo que hay que mirar de cada paso en **`~/filogenomica_<JobID>.out`**, en secciones que empiezan con `=== Paso 1`, `=== Paso 2`, etc.

Abre ese archivo con doble clic en el explorador de VS Code; se va llenando a medida que avanza. Si el trabajo se corta, vuelve a lanzar el mismo `sbatch`: retoma desde donde quedó.

| Carpeta en `~/Day06` | Contenido |
|---|---|
| `RAXML/` | Los 100 alineamientos |
| `scripts/` | El `sbatch` y los scripts que usa |
| `Resultados/` | Todo ya calculado, por si algo no termina a tiempo |
| `Resultados_Estudiante/` | **Tus** resultados |

> **¿Tu trabajo falló o no terminó a tiempo?** El trabajo hace todos los análisis desde cero; la carpeta `Resultados/` es solo un respaldo, con los mismos resultados ya calculados. Para usarla:
>
> ```bash
> mkdir -p ~/Day06/Resultados_Estudiante
> cp ~/Day06/Resultados/* ~/Day06/Resultados_Estudiante/
> ```
>
> Si no tienes la carpeta `~/Day06`, cópiala primero: `cp -r /home/courses/student29/Day06 ~/`. Y avísale al equipo docente, para revisar qué pasó.

En los pasos siguientes, los bloques de código muestran lo que corre el trabajo. **No hace falta que los corras tú.**

---

## Paso 1. Los alineamientos

Los archivos terminan en `.out-gb` porque salieron de Gblocks, pero son FASTA normales. El nombre de cada uno es el identificador del gen en OrthoDB.

<details>
<summary><b>¿Qué es OrthoDB?</b></summary>

[OrthoDB](https://www.orthodb.org) es una base de datos de **grupos de genes ortólogos**: para miles de genomas de eucariontes, bacterias y virus, agrupa los genes que descienden de un mismo gen ancestral por especiación (Kriventseva et al. 2019).

- **Es jerárquica.** Los grupos se definen a distintos niveles taxonómicos (vertebrados, peces con aletas radiadas, un orden…). Mientras más acotado el nivel, más fino es el grupo de ortólogos.
- **De ahí salen los genes de BUSCO.** Cada set de BUSCO (por ejemplo, el de Cyprinodontiformes que usamos) es una lista de grupos de OrthoDB que, en ese linaje, están presentes en **una sola copia** en casi todas las especies.
- **Cómo leer el nombre.** En `10500at28738`, `10500` es el número del grupo de ortólogos y `28738` es el identificador de NCBI Taxonomy del nivel donde se definió el grupo: Cyprinodontiformes.

Así, `10500at28738.out-gb` es el alineamiento del grupo de ortólogos 10500 de Cyprinodontiformes, ya filtrado con Gblocks. Para comprobar a qué grupo corresponde el número del nivel, búscalo en [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy) (por ejemplo, `28738`).

</details>

Ábrelos con doble clic en `~/Day06/RAXML/`, y mira la sección `=== Paso 1` del `.out`. Ahí aparece el resultado de este comando:

```bash
grep -c ">" RAXML/*.out-gb | cut -d: -f2 | sort | uniq -c    # número de genes y número de especies por gen
```

`100 35` significa que los 100 genes tienen las 35 especies.

> **Para pensar 1.** Todos los genes tienen las 35 especies. ¿Qué ganamos y qué perdemos al exigir que un gen esté en todos los genomas?

---

## Paso 2. Un árbol por gen con RAxML

El trabajo infiere un árbol de máxima verosimilitud para cada gen, con esta línea:

```bash
raxmlHPC-PTHREADS-SSE3 -T 2 -m GTRGAMMA -p 12345 -s gen.out-gb -n gen -w carpeta_de_salida
```

| Parte de la línea | Qué significa |
|---|---|
| `raxmlHPC` | RAxML (*Randomized Axelerated Maximum Likelihood*), versión para computación de alto rendimiento |
| `PTHREADS` | Usa **varios hilos** en un mismo nodo, que comparten la memoria. Otras versiones: sin sufijo (1 núcleo), `MPI` (varios nodos) e `HYBRID` (ambas) |
| `SSE3` | Usa las instrucciones **vectoriales** del procesador para calcular la verosimilitud más rápido. Hay versiones `AVX` y `AVX2`, más rápidas en procesadores nuevos |
| `-T 2` | Número de hilos de la versión `PTHREADS` (al menos 2); los mismos que `-c` en SLURM |
| `-m GTRGAMMA` | Modelo GTR con heterogeneidad de tasas entre sitios (Gamma) |
| `-p 12345` | Semilla: con la misma semilla se obtiene el mismo resultado |
| `-s`, `-n`, `-w` | Alineamiento, sufijo de los resultados y carpeta de salida |

> **¿El mismo modelo para todos los genes?** Todos usan la misma **familia** de modelo (GTR + Gamma), pero RAxML estima sus **parámetros por separado para cada gen**: frecuencias de bases, las 6 tasas de sustitución y el α de la Gamma. GTR es el modelo reversible más general (JC, K80, HKY y otros son casos particulares), así que se ajusta bien aunque los datos sigan un modelo más simple. Lo ideal sería elegir el mejor modelo para cada gen, por ejemplo con ModelFinder de IQ-TREE (`iqtree -s gen.fasta -m MFP`), y en una concatenación usar un modelo por partición (`-p particiones.nex -m MFP`). La selección de modelo también se hace en inferencia bayesiana. En este taller usamos GTR+G en todo (también en la concatenación con IQ-TREE) para que corra rápido y los análisis sean comparables.
>
> En Morales et al. (2024), los árboles de genes también se infirieron con GTRGAMMA; la selección de modelo se usó en los análisis bayesianos de la matriz de 12 genes (PartitionFinder para MrBayes, bModelTest para BEAST2).

Los 100 árboles quedan juntos en `ASTRAL_trees.tre`, uno por línea. La sección `=== Paso 2` muestra cuántos son y los avisos de RAxML que más se repiten:

```bash
grep -h "exactly identical" arboles_genes/RAxML_info.* | sort | uniq -c | sort -rn | head -5
```

> **Para pensar 2.** ¿Qué especies tienen secuencias idénticas con más frecuencia? ¿Qué árbol puede inferir RAxML entre dos secuencias idénticas y una tercera muy parecida?

---

## Paso 3. El árbol de especies con ASTRAL

```bash
astral -i ASTRAL_trees.tre -o ASTRAL_Orestias.tre 2> astral.log
grep "normalized quartet score" astral.log
```

- `-i`: los 100 árboles de genes.
- `-o`: el árbol de especies.
- `2> astral.log`: guarda los mensajes del programa.

**Cómo leer el resultado:**

- ***Normalized quartet score*** (sección `=== Paso 3`): proporción de los cuartetos de los árboles de genes que están en el árbol de especies. Va de 1/3 (genes sin acuerdo) a 1 (todos de acuerdo).
- **Número en cada nodo** de `ASTRAL_Orestias.tre`: probabilidad posterior local (**localPP**). No es un bootstrap. Resume cuánto apoyan los genes esa rama frente a sus dos alternativas.
- **Largo de las ramas internas:** en **unidades coalescentes** (generaciones / 2*N*e), no en sustituciones. Una rama corta significa mucha discordancia. Las ramas terminales no tienen largo: el árbol de ASTRAL no está en sustituciones ni en tiempo. Sirve para la **topología** (quién es grupo hermano de quién), que es nuestra pregunta; para estimar edades se necesita otro análisis.

El árbol lo verás dibujado en el paso 6. Si quieres explorarlo en FigTree, descarga `ASTRAL_Orestias.tre`; como no tiene raíz, selecciona la rama de *Odontesthes bonariensis* y usa **Reroot**.

> **Para pensar 3.** ¿Con quién agrupa *Orestias*? ¿Es lo que proponía Parenti (1981) con morfología?

---

## Paso 4. El árbol concatenado con IQ-TREE

```bash
iqtree -s alineamientos -m GTR+G -B 1000 -T 2 --seed 12345 --prefix concatenado
```

Al darle una **carpeta** en `-s`, IQ-TREE une todos los alineamientos que encuentra en una sola matriz. `-m GTR+G` es el **mismo modelo** que `-m GTRGAMMA` en RAxML (GTR con heterogeneidad de tasas Gamma): cada programa lo escribe a su manera. Aquí se aplica **un solo modelo a toda la matriz**, sin particiones; en `concatenado.iqtree` aparece como `GTR+F+G4` (F: frecuencias de bases observadas; G4: Gamma con 4 categorías). `-B 1000` calcula el soporte con *ultrafast bootstrap* (se considera alto desde 95). El árbol queda en `concatenado.treefile`.

---

## Paso 5. ¿Cuántos genes están de acuerdo?

Un nodo con soporte máximo puede tener muchos genes en contra. Con `-t 2`, ASTRAL informa para cada rama la proporción de genes que apoya cada una de las **tres** formas posibles de unir los cuatro grupos que la rodean:

- **q1:** la del árbol de especies.
- **q2** y **q3:** las dos alternativas.

```bash
astral -q ASTRAL_Orestias.tre -i ASTRAL_trees.tre -t 2 -o ASTRAL_cuartetos.tre 2> cuartetos.log
python3 ../scripts/04_tabla_cuartetos.py ASTRAL_cuartetos.tre tabla_cuartetos.tsv
```

`-q` le da a ASTRAL un árbol ya hecho: no busca uno nuevo, solo calcula q1, q2 y q3 para cada rama. El script de Python pasa ese resultado a una tabla, de mayor a menor discordancia. Sus primeras filas están en la sección `=== Paso 5`; la tabla completa, en `tabla_cuartetos.tsv`.

| Patrón | Interpretación |
|---|---|
| q1 alto, q2 ≈ q3 bajos | Poca discordancia, compatible con ILS |
| q1 algo mayor que q2 ≈ q3 | Mucha ILS: especiaciones muy seguidas |
| **q2 y q3 muy distintos** | La ILS sola no lo explica: introgresión, hibridación o error sistemático |
| q1 ≈ q2 ≈ q3 ≈ 1/3 | Los genes no resuelven la rama |

> **¿Qué es el error sistemático?** Un sesgo en la reconstrucción de los árboles de genes que los empuja siempre hacia **la misma** topología equivocada. No es una historia biológica, sino un artefacto del método o de los datos. El error **estocástico** (genes con pocos sitios informativos) se reparte al azar entre q2 y q3 y se diluye con más genes. El error **sistemático**, en cambio, sube una sola alternativa y **no se arregla agregando genes**, así que puede imitar la firma de la introgresión. Causas típicas: atracción de ramas largas (LBA), sesgo de composición (por ejemplo, contenido de GC), un modelo demasiado simple, parálogos tratados como ortólogos y errores de alineamiento. Pesa más en nodos antiguos (ver *Antes de empezar*). Para distinguirlo de la introgresión: el error sistemático se asocia a ramas largas o genes raros y suele cambiar al cambiar el modelo o sacar esos genes; la introgresión deja una señal coherente entre especies que pudieron estar en contacto.

> **Para pensar 4.** Busca *Poecilia formosa* + *P. latipinna*. ¿Qué tiene de raro? ¿Qué historia evolutiva produciría ese patrón?

> **Para pensar 5.** La rama que une a *Orestias* con *Anableps* y Poeciliidae (17 especies) tiene localPP = 1. ¿Qué porcentaje de los genes la apoya? ¿Son lo mismo soporte y concordancia?

---

## Paso 6. Comparar los dos árboles en R

Tienes dos árboles hechos con los mismos 100 genes y dos métodos distintos. Compararlos muestra en qué coinciden (lo más confiable) y en qué no (lo que hay que mirar con cuidado).

El trabajo corre `scripts/05_arboles_Orestias.R`, que enraíza los dos árboles, dice en qué clados difieren (sección `=== Paso 6`) y crea dos figuras en `Resultados_Estudiante`. Descárgalas a tu computador (en VS Code: clic derecho → **Download**):

- `arboles_100genes.png`
- `cuartetos_100genes.png`

**Cómo leer la figura 1 (los dos árboles):**

- **Izquierda y derecha:** el árbol de ASTRAL y el de concatenación, hechos con los mismos 100 genes y enraizados con *Odontesthes bonariensis*.
- **Colores:** *Orestias* en magenta, *Anableps* y Poeciliidae en rojo, *Fundulus* en azul y *Cyprinodon* en verde. El resto, en gris.
- **Números en amarillo:** para que se vean los nodos dudosos, la figura solo escribe los soportes menores a 0,95 (ASTRAL) o 95 (concatenación). **Si un nodo no tiene número, está bien apoyado.**
- **El orden vertical no importa.** *Gambusia affinis* aparece abajo de *G. holbrooki* en un árbol y arriba en el otro, pero es la misma relación: las ramas pueden girar en cada nodo. Lo que importa es quién comparte nodo con quién.
- **El largo de las ramas no significa nada aquí.** Se dibujaron así para que los nombres queden alineados.

**Cómo leer la figura 2 (los cuartetos del paso 5):**

- **Cada grupo de tres barras es una rama del árbol de ASTRAL.** Son las 8 con más discordancia, con la más discordante arriba. La rama que une a *Orestias* con *Anableps* y Poeciliidae no aparece porque tiene menos discordancia.
- **Azul (q1):** genes que apoyan esa rama. **Naranja (q2) y gris (q3):** genes que apoyan cada una de las dos alternativas. Las tres suman 1.
- **Línea punteada (1/3):** lo que tendría cada barra si los genes no mostraran ninguna preferencia. Si las tres están cerca de la línea, la rama no está resuelta.
- **Compara la naranja con la gris.** Si son parecidas, basta la ILS para explicar la discordancia. Si son muy distintas, hay algo más.

> **Para pensar 6.** Busca *Fundulus*. Los dos métodos lo ponen en el mismo lugar, pero ¿le dan la misma confianza? ¿Cuál te parece más honesto?

> **¿Quieres correr el script en tu computador?** Descarga `ASTRAL_Orestias.tre`, `concatenado.treefile`, `tabla_cuartetos.tsv` y `scripts/05_arboles_Orestias.R` a una misma carpeta. En RStudio, fija esa carpeta como directorio de trabajo (**Session → Set Working Directory → Choose Directory...**), instala `ape` si no lo tienes y corre el script.

---

## Para cerrar: dos escalas, dos tipos de datos

| | Entre géneros y familias (este taller) | Entre especies que introgresan (taller de Gabriela) |
|---|---|---|
| Tiempo | Decenas de millones de años | Divergencia reciente |
| Qué pregunta responde | ¿Quién es grupo hermano de quién? | ¿Hubo flujo génico, entre quiénes y en qué parte del genoma? |
| La discordancia es... | Ruido que hay que modelar (MSC) | La señal que queremos estudiar |
| Riesgo principal | Saturación, ramas largas, parálogos | Confundir ILS con introgresión |

**Para tu proyecto:** ¿a qué escala está tu pregunta? ¿Qué marcadores tienen variación a esa escala? ¿Te conviene agregar especies o agregar genes?

---

<details>
<summary><b>Discusión de las preguntas (ábrela después de responder)</b></summary>

**1.** Ganamos una matriz completa y comparable. Perdemos genes: al exigir los 35 genomas quedaron 902. Además, los que quedan son genes muy conservados, que no representan a todo el genoma.

**2.** Las cuatro *Orestias*, sobre todo *O. chungarensis* y *O. laucaensis*, idénticas en 78 de los 100 genes. En 22 genes las cuatro especies son idénticas. Con secuencias idénticas no hay información para ordenar el árbol.

**3.** *Orestias* es hermano de (*Anableps* + Poeciliidae), con localPP = 1. No agrupa con *Cyprinodon*, como proponía la clasificación morfológica de Parenti (1981). Con los 902 genes se obtiene lo mismo. *Fluviphylax*, el grupo hermano de *Orestias* en Morales et al. (2024), no aparece aquí porque no tenía genoma disponible: se detectó con el segundo set de datos (12 genes y 198 especies).

**4.** q1 = 0,51, q3 = 0,48 y q2 = 0,01. La mitad de los genes dice que *P. formosa* es hermana de *P. latipinna* y la otra mitad que lo es de *P. mexicana*. Casi ninguno une a *P. latipinna* con *P. mexicana*. La ILS no produce eso, porque predice q2 ≈ q3. *P. formosa* (la molly amazónica) es un **híbrido** entre una hembra de *P. mexicana* y un macho de *P. latipinna*, y se reproduce de forma clonal (Warren et al. 2018). Ningún árbol bifurcado puede representarla: necesita una **red**. En los 902 genes el reparto es 440, 439 y 23.

**5.** La apoya cerca del 75 % de los genes (78 % en los 902). No son lo mismo: el **soporte** dice cuán seguros estamos de la rama; la **concordancia**, cuántos genes la comparten. Con muchos genes, el soporte llega a 1 aunque la concordancia sea moderada.

**6.** Los dos métodos acercan *Fundulus* al grupo de *Orestias*, pero la concatenación le da 90 de bootstrap y ASTRAL solo 0,64. Con los 902 genes, *Fundulus* queda como hermano de *Cyprinodon*. Es una rama interna muy corta: con 100 genes sorteados al azar entre los 902, ese clado se recupera en el 85 % de los sorteos; con 200 o más, en todos. ASTRAL advierte la incertidumbre. La concatenación suma sitios y puede parecer más segura de lo que debería. *Orestias* por dentro también cambia: la concatenación une *O. ascotanensis* con *O. gloriae* (bootstrap 63), igual que los 902 genes, y ASTRAL no (0,58).

**Qué muestran las dos figuras (paso 6)**

**Figura 1.** Los dos métodos coinciden en casi todo. *Orestias* queda con *Anableps* y Poeciliidae, lejos de *Cyprinodon*, y ese nodo no tiene número en ninguno de los dos árboles: es el resultado más sólido del taller. La única diferencia entre los árboles está dentro de *Orestias*: ASTRAL une a *O. gloriae* con *O. chungarensis* y *O. laucaensis* (0,58), y la concatenación la une con *O. ascotanensis* (63). Ninguno de los dos está seguro.

**Figura 2.** Muestra tres situaciones distintas:

- ***X. couchianus* + *X. maculatus*:** la barra azul es larga, y la naranja y la gris son iguales (0,17). Es lo que se espera cuando solo hay ILS.
- ***P. formosa* + *P. latipinna*:** la azul y la gris casi empatan (0,51 y 0,48), y la naranja casi no existe (0,01). Es la huella de un origen híbrido.
- ***O. chungarensis* + *O. gloriae* + *O. laucaensis*:** las tres barras están cerca de 1/3. Los genes no resuelven esa rama: estas especies son muy recientes y en muchos genes sus secuencias son idénticas.

**Otras preguntas sobre la tabla de cuartetos (paso 5)**

**¿En *Fundulus* también hay introgresión?** En la fila de 18 especies, q2 = 0,24 y q3 = 0,36. Con 100 genes, esa diferencia (24 contra 36) todavía puede ser azar. Con los 902 genes se mantiene (18 % y 36 %), así que la ILS sola no la explica, pero podría deberse tanto a introgresión antigua como a error por ramas largas. En *P. formosa* la diferencia es de 1 contra 48, y ahí no hay duda.

**¿*O. woworae* es una *Orestias*?** No, es *Oryzias woworae*, uno de los tres grupos externos. La tabla abrevia los géneros, y *Orestias* y *Oryzias* empiezan con la misma letra.

</details>

---

## Referencias

- Minh BQ, Hahn MW, Lanfear R (2020). New methods to calculate concordance factors for phylogenomic datasets. *Mol Biol Evol* 37:2727–2733. https://doi.org/10.1093/molbev/msaa106
- Kriventseva EV et al. (2019). OrthoDB v10: sampling the diversity of animal, plant, fungal, protist, bacterial and viral genomes for evolutionary and functional annotations of orthologs. *Nucleic Acids Res* 47:D807–D811. https://doi.org/10.1093/nar/gky1053
- Morales P et al. (2024). Genomes of the *Orestias* pupfish from the Andean Altiplano shed light on their evolutionary history and phylogenetic relationships within Cyprinodontiformes. *BMC Genomics* 25:614. https://doi.org/10.1186/s12864-024-10416-w
- Stamatakis A (2014). RAxML version 8. *Bioinformatics* 30:1312–1313. https://doi.org/10.1093/bioinformatics/btu033
- Warren WC et al. (2018). Clonal polymorphism and high heterozygosity in the celibate genome of the Amazon molly. *Nat Ecol Evol* 2:669–679. https://doi.org/10.1038/s41559-018-0473-y
- Zhang C, Rabiee M, Sayyari E, Mirarab S (2018). ASTRAL-III. *BMC Bioinformatics* 19(Suppl 6):153. https://doi.org/10.1186/s12859-018-2129-y
