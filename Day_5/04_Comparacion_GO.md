# Taller 4: Comparación de métodos y enriquecimiento funcional

**Día 5 (tarde) · Objetivo:** cruzar los candidatos de RAiSD, SweepFinder2 y PBS para encontrar los candidatos más robustos, y preguntar qué funciones biológicas aparecen, **sin caer en las trampas del enriquecimiento**.

> **Cómo leer este práctico**
> - Los bloques que dicen `bash` son **comandos**: se copian y se pegan en la terminal.
> - Los bloques que dicen `text` son **salidas de ejemplo**: **no se copian**.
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

Ya generaron un Manhattan en cada taller. Ábranlos lado a lado en VS Code:

```bash
cd ~/Day05_Seleccion/Resultados
ls Manhattan_*.png
```

- `Manhattan_RAISD.png`: RAiSD en todo el cromosoma 9.
- `Manhattan_PBS.png`: PBS en los primeros 20 Mb.
- `Manhattan_SF2.png`: SweepFinder2.

En todos, el gráfico usa **todas** las posiciones (o ventanas), no solo las candidatas: así se ve el contexto de cada pico.

- ¿Ven picos que superen la línea roja punteada (top 1%)? ¿Y la azul (umbral neutral, en RAiSD)?
- En los primeros 20 Mb, ¿coinciden los picos de RAiSD con los de PBS?

### 1.1 "Highlight": ¿cayó mi gen en un barrido?

Supongamos que nos interesa un gen en particular, por ejemplo uno que les llamó la atención en el desafío del Taller 1. ¿Está bajo selección? El script lo marca en el Manhattan:

```bash
cd ~/Day05_Seleccion/Resultados
head genes_candidatos_raisd.txt                 # elijan uno de la lista
GEN=NOMBRE_DEL_GEN                              # reemplacen por el gen elegido
ESTR=$(grep P95_max umbral_neutral.txt | cut -f2)
Rscript $S/plot_manhattan.R raisd RAiSD_Report.SANTIAGO $GEN $ESTR ../Data/CDS_genes_chr9.bed
Rscript $S/plot_manhattan.R pbs pbs_santiago.tsv $GEN
ls Manhattan_*_${GEN}.png
```

Abran las imágenes `Manhattan_RAISD_<gen>.png` y `Manhattan_PBS_<gen>.png`. Si la franja verde (el gen) cae sobre un pico, tienen un candidato. Si cae sobre un pico **en los dos gráficos**, tienen un candidato fuerte. (Si el gen está fuera de los primeros 20 Mb, el script del PBS avisa que está fuera de la región analizada y no lo marca.)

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

En la prueba del taller, RAiSD tenía 10 genes y PBS 9 en los 20 Mb, y **no compartían ninguno**. Con listas tan cortas, el número esperado por azar está muy por debajo de 1, así que 0 es lo esperable. Esto calza con lo que vimos en el Taller 1: RAiSD marca regiones de baja diversidad que en buena parte son compartidas por todas las poblaciones, y PBS busca lo propio de Santiago. Miden cosas distintas.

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
cat universo_genes.txt          # para copiarla en g:Profiler
```

**Otras trampas:**
- **Genes en tándem** (receptores olfativos, MHC): un solo barrido abarca varios genes vecinos de la misma familia y "cuenta" como muchos.
- **Largo del gen:** los genes largos tienen más SNPs y caen más seguido en las listas.

## 4. Enriquecimiento funcional (Gene Ontology)

Como trabajamos con un dataset reducido (un cromosoma, 7 individuos), es probable que la intersección tenga pocos genes. Por eso haremos el enriquecimiento con la lista de RAiSD (todo el cromosoma) y, si tiene suficientes genes, también con la de consenso.

Hay muchas plataformas para esto (g:Profiler, PANTHER, Metascape, entre otras). Usaremos **g:Profiler**, porque permite indicar un universo propio de forma sencilla.

### 4.1 ¿Por qué usamos otra rata? (ortología)

- **El problema:** el genoma de nuestra especie (*Rattus rattus*) está pobremente anotado. Muchos genes no tienen función descrita en las bases de datos de Gene Ontology.
- **La solución:** usamos a su "prima" de laboratorio, *Rattus norvegicus*. Como son evolutivamente muy cercanas, asumimos que un gen con el mismo nombre cumple la misma función en ambas ratas. *R. norvegicus* es un organismo modelo y tiene casi todos sus genes descritos funcionalmente.
- **El costo:** los genes `LOC…` de *R. rattus* casi nunca tienen un nombre equivalente en *R. norvegicus*, así que g:Profiler no los reconoce y quedan fuera del análisis. Revisen cuántos genes de su lista fueron reconocidos.

### 4.2 Pasos en g:Profiler

1. Entren a https://biit.cs.ut.ee/gprofiler/gost
2. **Organism:** *Rattus norvegicus*.
3. Peguen la lista de candidatos: `genes_candidatos_raisd.txt`. Si la intersección tiene suficientes genes (al menos ~10), prueben también con `comun_raisd_pbs.txt`.
4. En **Advanced options → Statistical domain scope**, elijan **Custom** y peguen `universo_genes.txt`.
5. Corran el análisis **dos veces**: con el universo propio y con el universo por defecto ("only annotated genes").

> **Alternativa:** si prefieren Metascape (https://metascape.org), elijan *Rattus norvegicus* en "Input Species" y "Analysis Species". El "Express Analysis" usa el genoma completo como universo; para usar el propio, vayan a "Custom Analysis".

**Preguntas:**
- ¿Cambian las categorías enriquecidas entre ambos análisis?
- ¿Alguna categoría significativa está formada por genes vecinos en tándem? Revisen las posiciones en `CDS_genes_chr9.bed`.
- ¿Cuántos genes de su lista no fueron reconocidos por g:Profiler? ¿Qué sesgo introduce eso?

> Pavlidis et al. (2012) mostraron que listas de genes **al azar** producen "historias" de enriquecimiento convincentes. Un enriquecimiento es una hipótesis para seguir investigando, no una conclusión.

**Referencias:** Pavlidis et al. 2012 (*Mol Biol Evol*); Raudvere et al. 2019 (*Nucleic Acids Res*, g:Profiler); Zhou et al. 2019 (*Nat Commun*, Metascape).
