# Taller 4: Comparación de métodos y enriquecimiento funcional

**Día 5 (tarde) · Objetivo:** cruzar los candidatos de RAiSD, SweepFinder2 y PBS para encontrar los candidatos más robustos, y preguntar qué funciones biológicas aparecen, **sin caer en las trampas del enriquecimiento**.

> **Cómo leer este práctico**
> - Los bloques que dicen `bash` son **comandos**: se copian y se pegan en la terminal.
> - Los bloques dentro de un recuadro **Note** son **salidas de ejemplo**: **no se copian**.
> - Cada bloque que genera archivos parte con `cd ~/Day05_Seleccion/Resultados`.

 ---

Continúen en `~/Day05_Seleccion/Resultados` con el ambiente activo (Taller 1, paso 0).

A esta altura tienen varias listas de genes candidatos:
- `genes_candidatos_raisd.txt`: genes en las posiciones de RAiSD sobre el umbral neutral (Taller 1).
- `genes_candidatos_pbs.txt`: genes en el top 5% de las ventanas de PBS (Taller 3).
- `genes_candidatos_sf2.txt`: genes en el top 1% de SweepFinder2 (Taller 2).

Al final de esta sesión tendrán:
- Los gráficos de los barridos y del PBS, comparados lado a lado.
- Una lista de genes **de consenso**, apoyada por más de un método.
- Una interpretación de qué funciones biológicas aparecen, y de cuánto confiar en ella.

## 1. Visualización: ¿coinciden los picos?

Ya generaron un Manhattan en cada taller. Ábranlos lado a lado en VS Code o, si se conectan por el navegador, en el explorador de archivos ("Files") del dashboard del NLHPC:

```bash
cd ~/Day05_Seleccion/Resultados
ls Manhattan_*.png
```

- `Manhattan_RAISD.png`: RAiSD en todo el cromosoma 9.
- `Manhattan_PBS.png`: PBS en los primeros 20 Mb.
- `Manhattan_SF2.png`: SweepFinder2.

En todos, el gráfico usa **todas** las posiciones (o ventanas), no solo las candidatas: así se ve el contexto de cada pico.

Comparar tres imágenes separadas cuesta, porque cada una tiene su propia escala. Este script pone los escaneos uno bajo el otro, con el **mismo eje X**, y agrega un cuarto panel con la diversidad (π) de Santiago que calculó pixy:

```bash
cd ~/Day05_Seleccion/Resultados
Rscript $S/plot_comparacion.R
```

Abran `Comparacion_metodos.png`. El fondo gris marca la parte del cromosoma donde no hay PBS ni π (más allá de los 20 Mb).

- ¿Ven picos que superen la línea roja punteada (top 1%)? ¿Y la azul (umbral neutral, en RAiSD)?
- En los primeros 20 Mb, ¿coinciden los picos de RAiSD, SweepFinder2 y PBS?
- Los picos de RAiSD, ¿caen donde π es bajo? Recuerden la sección 2.4 del Taller 1.

### 1.1 "Highlight": ¿cayó mi gen en un barrido?

Supongamos que nos interesa un gen en particular, por ejemplo uno que les llamó la atención en el desafío del Taller 1. ¿Está bajo selección? El script lo marca en el Manhattan:

Primero recuerden qué genes salieron en cada método (las listas quedaron muy arriba en la terminal):

```bash
cd ~/Day05_Seleccion/Resultados
for f in genes_candidatos_raisd.txt genes_candidatos_sf2.txt genes_candidatos_pbs.txt; do
  echo "=== $f ($(wc -l < $f) genes) ==="
  cat $f | paste -sd' '                         # en una sola línea, separados por espacios
done
```

Elijan uno y márquenlo:

```bash
cd ~/Day05_Seleccion/Resultados
GEN=NOMBRE_DEL_GEN                              # reemplacen por el gen elegido
ESTR=$(grep P95_max umbral_neutral.txt | cut -f2)
Rscript $S/plot_manhattan.R raisd RAiSD_Report.SANTIAGO $GEN $ESTR ../Data/CDS_genes_chr9.bed
Rscript $S/plot_manhattan.R pbs pbs_santiago.tsv $GEN
Rscript $S/plot_comparacion.R $GEN              # el gen marcado en los cuatro paneles
ls Manhattan_*_${GEN}.png Comparacion_metodos_${GEN}.png
```

Abran `Comparacion_metodos_<gen>.png` (y, si quieren el detalle, `Manhattan_RAISD_<gen>.png` y `Manhattan_PBS_<gen>.png`). Si la franja verde (el gen) cae sobre un pico, tienen un candidato. Si cae sobre un pico **en los dos gráficos**, tienen un candidato fuerte. (Si el gen está fuera de los primeros 20 Mb, el script del PBS avisa que está fuera de la región analizada y no lo marca.)

## 2. Intersección de candidatos

Un método puede dar falsos positivos, y cada método tiene puntos ciegos distintos: RAiSD busca barridos **dentro** de Santiago, y PBS busca diferenciación **solo** en Santiago respecto de las otras poblaciones. Si dos métodos distintos señalan el mismo gen, la evidencia es mucho más robusta.

**Ojo con la región comparada:** el PBS solo se calculó en los primeros 20 Mb del cromosoma. Para que la comparación sea justa, primero dejamos los candidatos de RAiSD de esa misma región:

```bash
cd ~/Day05_Seleccion/Resultados
awk '$2 <= 20000000' cand_raisd.bed > cand_raisd_20Mb.bed
bedtools intersect -a cand_raisd_20Mb.bed -b ../Data/CDS_genes_chr9.bed -wb | cut -f 8 | sort -u > genes_raisd_20Mb.txt

wc -l genes_raisd_20Mb.txt genes_candidatos_pbs.txt
comm -12 genes_raisd_20Mb.txt genes_candidatos_pbs.txt > comun_raisd_pbs.txt
wc -l comun_raisd_pbs.txt
cat comun_raisd_pbs.txt
```

`comm -12` muestra solo las líneas presentes en **ambos** archivos (los dos tienen que estar ordenados, por eso el `sort -u`).

Agreguen la lista de SweepFinder2 (de los mismos 20 Mb) y busquen los genes señalados por al menos dos de los tres métodos:

```bash
cd ~/Day05_Seleccion/Resultados
awk '$2 <= 20000000' top1_sf2.bed | bedtools intersect -a - -b ../Data/CDS_genes_chr9.bed -wb | cut -f 8 | sort -u > genes_sf2_20Mb.txt
cat genes_raisd_20Mb.txt genes_candidatos_pbs.txt genes_sf2_20Mb.txt \
  | sort | uniq -c | awk '$1 >= 2 {print $2}' > genes_2_o_mas_metodos.txt
wc -l genes_sf2_20Mb.txt genes_2_o_mas_metodos.txt
```

### 2.1 ¿Cuántos genes en común esperaríamos por azar?

Antes de interpretar la intersección, necesitamos una referencia. Si dos métodos eligieran genes **al azar** dentro de los mismos 20 Mb, ¿cuántos compartirían? Se calcula así: (genes de la lista A × genes de la lista B) / (genes posibles en la región).

```bash
cd ~/Day05_Seleccion/Resultados
# Genes posibles: los que tienen al menos un SNP en los 20 Mb
UNIV=$(awk '$2 <= 20000000' ../Data/CDS_genes_chr9.bed | bedtools intersect -u -a - -b santiago_chr9.vcf.gz | cut -f4 | sort -u | wc -l)
A=$(wc -l < genes_raisd_20Mb.txt); B=$(wc -l < genes_candidatos_pbs.txt)
echo "Genes posibles en 20 Mb: $UNIV | RAiSD: $A | PBS: $B"
echo "En común esperados por azar: $(awk -v a=$A -v b=$B -v u=$UNIV 'BEGIN{printf "%.2f", a*b/u}')"
echo "En común observados: $(wc -l < comun_raisd_pbs.txt)"
```

En la prueba del taller salió esto:

> [!NOTE]
> ```text
> Genes posibles en 20 Mb: 215 | RAiSD: 19 | PBS: 9
> En común esperados por azar: 0.80
> En común observados: 0
> ```

RAiSD y PBS **no compartían ningún gen**. Con listas tan cortas, el número esperado por azar es menor que 1, así que 0 no es sorprendente: no hay evidencia de que los dos métodos coincidan más (ni menos) que por azar. SweepFinder2 aportó 12 genes en la misma región, y solo 2 genes aparecieron en dos o más métodos. Esto calza con lo que vimos en el Taller 1: RAiSD marca regiones de baja diversidad que en buena parte son compartidas por todas las poblaciones, y PBS busca lo propio de Santiago. Miden cosas distintas.

### 2.2 Diagrama de Venn

Las listas son texto plano, así que no hace falta descargarlas: las imprimimos en pantalla y las copiamos.

```bash
cd ~/Day05_Seleccion/Resultados
echo "--- LISTA RAiSD, primeros 20 Mb (copiar abajo) ---"
cat genes_raisd_20Mb.txt
echo -e "\n--- LISTA PBS (copiar abajo) ---"
cat genes_candidatos_pbs.txt
echo -e "\n--- LISTA SF2, primeros 20 Mb (copiar abajo) ---"
cat genes_sf2_20Mb.txt
```

Peguen cada lista en una columna de https://bioinformatics.psb.ugent.be/webtools/Venn/

**Preguntas:**
- ¿Cuántos genes están en la intersección (el centro)? Esos son sus candidatos con mayor respaldo.
- ¿Es más o menos de lo que esperarían por azar (sección 2.1)?
- Un gen con barrido en Santiago (RAiSD) pero sin PBS alto, ¿qué historia sugiere? ¿Y uno con PBS alto pero sin barrido?

En un trabajo completo nos quedaríamos con los genes de la intersección de los métodos, o mejor aún, con los que aparecen en dos o más de tres métodos.

## 3. El universo de genes: la trampa más común

Tener una lista de nombres como `LOC116909089` o `Tsc2` no nos dice qué función biológica está siendo seleccionada en conjunto (¿inmunidad?, ¿metabolismo?, ¿reproducción?). Para eso se hace un **análisis de enriquecimiento**, que pregunta: *¿hay más genes de la categoría X en mi lista de lo que esperaría por azar?* El "por azar" depende de **contra qué se compara** (el universo o *background*).

**Ejemplo numérico (hipotético):** 40 candidatos del cromosoma 9, 8 en la categoría X. La categoría tiene 1.200 genes en el genoma, pero 300 están en el cromosoma 9 (un grupo de genes en tándem).

| Universo | Esperados en X | p |
|---|---|---|
| Genoma completo (22.000 genes) | 2,2 | 1,2 × 10⁻³ → "enriquecido" |
| Solo cromosoma 9 (2.000 genes) | 6,0 | 0,24 → nada |

Si los candidatos salen de un solo cromosoma, comparar contra todo el genoma confunde "enriquecido en mi lista" con "enriquecido en mi cromosoma".

**El universo correcto: los genes que tenían SNPs en su dataset**, porque solo esos podían salir como candidatos:

```bash
cd ~/Day05_Seleccion/Resultados
bedtools intersect -u -a ../Data/CDS_genes_chr9.bed -b santiago_chr9.vcf.gz | cut -f4 | sort -u > universo_genes.txt
wc -l universo_genes.txt
```

Esta lista es larga (cientos de genes) y no cabe en la pantalla de la terminal, así que **no la copien desde ahí**: ábranla en el explorador de archivos de VS Code o del dashboard (carpeta `Day05_Seleccion/Resultados`), seleccionen todo con `Ctrl + A` y cópienla con `Ctrl + C`. También pueden descargarla a su computador. Lo mismo sirve para cualquier lista larga.

**Otras trampas:**
- **Genes en tándem** (receptores olfativos, MHC): un solo barrido abarca varios genes vecinos de la misma familia y "cuenta" como muchos.
- **Largo del gen:** los genes largos tienen más SNPs y caen más seguido en las listas.

## 4. Enriquecimiento funcional (Gene Ontology)

Como trabajamos con un dataset reducido (un cromosoma, 7 individuos), es probable que la intersección tenga pocos genes. Por eso haremos el enriquecimiento con la lista de RAiSD (todo el cromosoma) y, si tiene suficientes genes, también con la de consenso.

Hay muchas plataformas para esto (g:Profiler, PANTHER, Metascape, entre otras). Usaremos **g:Profiler**, porque permite indicar un universo propio de forma sencilla.

### 4.1 ¿Por qué usamos otra rata? (ortología)

- **El problema:** el genoma de *Rattus rattus* tiene una buena anotación **estructural**: NCBI predijo dónde están los genes y los nombró por similitud con otras especies (de ahí sale `CDS_genes_chr9.bed`). Lo que le falta es anotación **funcional**: las bases de datos de Gene Ontology que usan g:Profiler y similares no incluyen a *R. rattus*, y los genes `LOC…` no tienen función asignada.
- **La solución:** usamos a su "prima" de laboratorio, *Rattus norvegicus*. Como son evolutivamente muy cercanas, asumimos que un gen con el mismo nombre cumple la misma función en ambas ratas. *R. norvegicus* es un organismo modelo y tiene la mayoría de sus genes descritos funcionalmente.
- **El costo:** los genes `LOC…` de *R. rattus* casi nunca tienen un nombre equivalente en *R. norvegicus*, así que g:Profiler no los reconoce y quedan fuera del análisis. Revisen cuántos genes de su lista fueron reconocidos.

### 4.2 Pasos en g:Profiler

1. Entren a https://biit.cs.ut.ee/gprofiler/gost
2. **Organism:** *Rattus norvegicus*.
3. Peguen la lista de candidatos: `genes_candidatos_raisd.txt`. Si la intersección tiene suficientes genes (al menos ~10), prueben también con `comun_raisd_pbs.txt`.
4. En **Advanced options → Statistical domain scope**, elijan **Custom** y peguen `universo_genes.txt`.
5. Corran el análisis **dos veces**: con el universo propio y con el universo por defecto ("only annotated genes").

> **Alternativa:** si prefieren Metascape (https://metascape.org), elijan *Rattus norvegicus* en "Input Species" y "Analysis Species". El "Express Analysis" usa el genoma completo como universo; para usar el propio, vayan a "Custom Analysis".

### 4.3 Cómo leer el resultado

g:Profiler muestra dos vistas:

- **Overview:** un gráfico tipo Manhattan de **categorías**, no de posiciones. En el eje X están las fuentes (GO:MF función molecular, GO:BP proceso biológico, GO:CC componente celular, KEGG y Reactome rutas metabólicas, HP fenotipos humanos, etc.) y en el eje Y, −log₁₀(p ajustado). Cada círculo es una categoría significativa. **Si solo se ven las barras de colores de abajo, sin círculos, ninguna categoría resultó significativa.**
- **Detailed Results:** la tabla de categorías, con su nombre, su ID y su **p ajustado** (`p_adj`, corregido por la cantidad de categorías probadas). A la derecha hay una matriz con sus genes en las columnas: una casilla de color significa que ese gen pertenece a esa categoría (el color indica el tipo de evidencia; por ejemplo, las anotaciones electrónicas, IEA, son las más débiles). Si en las opciones eligieron mostrar todos los resultados y no solo los significativos, verán categorías con `p_adj = 1.000`: tienen alguno de sus genes, pero no más de lo esperado por azar.
- **Query Info:** cuántos de sus genes reconoció g:Profiler. Los que no reconoció quedaron fuera del análisis.

**Lo más probable es que no salga nada significativo, y está bien.** Con unas decenas de genes de un solo cromosoma, de los cuales g:Profiler no reconoce varios, y con un universo pequeño, el análisis tiene muy poco poder. "Ninguna categoría enriquecida" es un resultado válido: dice que, con estos datos, no hay evidencia de que la selección haya actuado sobre una función en particular. Es mejor que una historia convincente construida sobre categorías que no resisten la corrección por pruebas múltiples.

> [!WARNING]
> **Si usan Metascape, miren la columna `Log10(q)`, no los gráficos.** Con la misma lista de RAiSD, Metascape muestra barras, redes de términos y un módulo de proteínas que parecen un resultado, mientras g:Profiler no muestra nada. No se contradicen. En la prueba del taller:
> - El gráfico de barras de Metascape usa el **p sin corregir** (`Log10(P)`, hasta −4,9). La columna `Log10(q)` es el p corregido por pruebas múltiples, y el mejor término llegó a −1,21 (q ≈ 0,06): **ninguno es significativo**, igual que en g:Profiler.
> - El "Express Analysis" usa **todo el genoma** como universo, no el de ustedes (sección 3).
> - Varios de los términos de arriba (señalización NF-κB por Dectin-1, regulación de la ornitina descarboxilasa, degradación de la ciclina D) salen de los **mismos tres genes del proteasoma** (*Psmd11*, *Psmd12*, *Psmb3*, el módulo de la red de proteínas). Las subunidades del proteasoma participan en decenas de rutas de Reactome, así que tres genes inflan muchos términos a la vez. Revisen además en `CDS_genes_chr9.bed` si esos genes están cerca entre sí: si lo están, puede ser un solo barrido que arrastró varios genes vecinos.
>
> Es el ejemplo de Pavlidis et al. (2012) en vivo: una historia biológica convincente ("inmunidad innata y ciclo celular") que no resiste la corrección por pruebas múltiples.

**Preguntas:**
- ¿Cambian las categorías enriquecidas entre ambos análisis?
- ¿Alguna categoría significativa está formada por genes vecinos en tándem? Revisen las posiciones en `CDS_genes_chr9.bed`.
- ¿Cuántos genes de su lista no fueron reconocidos por g:Profiler? ¿Qué sesgo introduce eso?

> Pavlidis et al. (2012) mostraron que listas de genes **al azar** producen "historias" de enriquecimiento convincentes. Un enriquecimiento es una hipótesis para seguir investigando, no una conclusión.

**Referencias:** Pavlidis et al. 2012 (*Mol Biol Evol*); Raudvere et al. 2019 (*Nucleic Acids Res*, g:Profiler); Zhou et al. 2019 (*Nat Commun*, Metascape).
