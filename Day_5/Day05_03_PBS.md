# Taller 3: ¿Qué cambió solo en Santiago? PBS con pixy

**Día 5 · Modelo de estudio:** *Rattus rattus*, Santiago frente a Brasil y Madre de Dios, cromosoma 9 (primeros 20 Mb)

RAiSD y SweepFinder2 miran **dentro** de Santiago. Ahora preguntamos algo distinto: **¿qué regiones se diferenciaron solo en Santiago**, y no en las otras poblaciones?

> **Cómo leer este práctico**
> - Los bloques que dicen `bash` son **comandos**: se copian y se pegan en la terminal.
> - Los bloques que dicen `text` son **salidas de ejemplo**: **no se copian**.
> - Cada bloque que genera archivos parte con `cd ~/Day05_Seleccion/Resultados`.

 ---

Continúen en `~/Day05_Seleccion/Resultados` con el ambiente activo (Taller 1, paso 0). Si abrieron una sesión nueva, repitan el `srun` y la activación del ambiente.

## 1. La idea: PBS

Con tres poblaciones, las Fst entre pares se transforman en "distancias" que se pueden sumar:

$$
T = -\ln(1 - F_{ST})
$$

$$
PBS_{Santiago} = \frac{T_{S,B} + T_{S,M} - T_{B,M}}{2}
$$

donde S = Santiago, B = Brasil y M = Madre de Dios.

¿Por qué transformar la Fst? La Fst no se puede sumar: no crece en proporción al tiempo de divergencia, sino que se satura cerca de 1. La transformación T = −ln(1 − Fst) la convierte en algo proporcional al tiempo de divergencia (en unidades de deriva), y eso sí se puede sumar como largos de ramas.

Con tres poblaciones hay tres distancias, y un árbol sin raíz de tres ramas: la distancia S–B es la rama de S más la de B, y así con los otros pares. Si sumamos S–B y S–M, contamos dos veces la rama de S y una vez las de B y M; si restamos B–M, quitamos las de B y M. Queda dos veces la rama de S, y por eso dividimos por 2.

PBS es el **largo de la rama de Santiago** en un árbol de tres poblaciones. Si en una región solo la rama de Santiago se alarga, algo pasó ahí solo en Santiago: un candidato a adaptación local.

**Ejemplo clásico:** el gen EPAS1 y la adaptación a la altura en tibetanos, comparados con han y daneses (Yi et al. 2010).

## 2. ¿Por qué pixy y no vcftools?

Para calcular diversidad y Fst por ventana hay que dividir por **todos los sitios** de la ventana, incluidos los **invariantes**. Si se usa un VCF solo con variantes, el denominador queda chico y la diversidad se infla. Lo mismo vimos con el SFS en fastsimcoal2. pixy usa un VCF con todos los sitios y maneja bien los datos faltantes.

```bash
cd ~/Day05_Seleccion/Resultados
bcftools view -H ../Data/allsites_chr9_20Mb.vcf.gz | cut -f5 | sort | uniq -c | sort -k1,1nr | head -4
```

La mayoría de los sitios tienen ALT = "." (invariantes).

## 3. Correr pixy

```bash
cd ~/Day05_Seleccion/Resultados
pixy --stats pi fst \
     --vcf ../Data/allsites_chr9_20Mb.vcf.gz \
     --populations ../Data/popmap.txt \
     --window_size 50000 \
     --n_cores 1 \
     --output_prefix chr9
ls chr9_*
```

⏳ Si tarda más de 10 minutos: `cp ../Data/respaldo/chr9_fst.txt ../Data/respaldo/chr9_pi.txt .`

Ventanas de 50 kb: con 5–7 individuos por población, ventanas más chicas dan Fst muy ruidosas.

## 4. Calcular PBS

Usamos Brasil y Madre de Dios como poblaciones de comparación. Argentina probablemente es cercana a Santiago (revisen el PCA de Pame), y usarla como comparación "esconde" lo que comparten.

### 4.1 Una ventana a mano

Primero miremos qué entregó pixy. Cada línea es **un par de poblaciones en una ventana**:

```bash
cd ~/Day05_Seleccion/Resultados
head -4 chr9_fst.txt
```

Las columnas son: población 1, población 2, cromosoma, inicio y fin de la ventana, Fst (`avg_wc_fst`, de Weir y Cockerham) y número de SNPs. Con cuatro poblaciones hay 6 pares por ventana; para el PBS de Santiago usamos 3.

Calculemos el PBS de **una** ventana, paso a paso. Elijan una (por ejemplo, la que empieza en 1.000.001):

```bash
cd ~/Day05_Seleccion/Resultados
W=1000001

# 1. Las tres Fst que necesitamos en esa ventana
awk -F'\t' -v w=$W 'NR > 1 && $4 == w' chr9_fst.txt | grep -v argentina

# 2. T = -ln(1 - Fst) para cada par, y el PBS
awk -F'\t' -v w=$W 'NR > 1 && $4 == w {
       f = $6; if (f < 0) f = 0; if (f > 0.999) f = 0.999
       par = ($1 < $2) ? $1 "-" $2 : $2 "-" $1
       T[par] = -log(1 - f)
       printf "%-22s Fst = %7.4f   T = %7.4f\n", par, f, T[par] }
     END { printf "\nPBS Santiago = (%.4f + %.4f - %.4f) / 2 = %.4f\n",
           T["brasil-santiago"], T["madrededios-santiago"], T["brasil-madrededios"],
           (T["brasil-santiago"] + T["madrededios-santiago"] - T["brasil-madrededios"]) / 2 }' chr9_fst.txt
```

Dos detalles:
- **Fst negativas:** con pocos individuos, el estimador de Weir y Cockerham puede dar valores levemente negativos cuando no hay diferenciación. Las llevamos a 0. Y si Fst = 1, el logaritmo no existe; la llevamos a 0,999.
- **`awk` y `log`:** en `awk`, `log` es el logaritmo **natural** (ln), que es el que pide la fórmula.

### 4.2 Todas las ventanas (script)

El script `calcular_pbs.py` hace exactamente lo mismo para todas las ventanas. Ábranlo con `cat $S/calcular_pbs.py`: son unas 20 líneas.

```bash
cd ~/Day05_Seleccion/Resultados
python $S/calcular_pbs.py chr9_fst.txt santiago brasil madrededios > pbs_santiago.tsv
head pbs_santiago.tsv

# Comprueben que su ventana da lo mismo que a mano
awk -v w=$W '$2 == w' pbs_santiago.tsv

Rscript $S/plot_manhattan.R pbs pbs_santiago.tsv
```

## 5. Ventanas candidatas y genes

```bash
cd ~/Day05_Seleccion/Resultados
sort -k4,4gr pbs_santiago.tsv | grep -v window > pbs_ordenado.tsv
TOTAL=$(wc -l < pbs_ordenado.tsv); N=$(( TOTAL / 100 )); [ $N -lt 1 ] && N=1
head -n $N pbs_ordenado.tsv | awk -v OFS='\t' '{print $1, $2-1, $3, $4}' > top1_pbs.bed
bedtools intersect -a top1_pbs.bed -b ../Data/CDS_genes_chr9.bed -wb > pbs_hits.txt
cut -f 8 pbs_hits.txt | sort -u > genes_candidatos_pbs.txt
wc -l genes_candidatos_pbs.txt
```

**Preguntas:**
- ¿Las ventanas con PBS alto coinciden con los picos de RAiSD en los mismos 20 Mb?
- Aquí también usamos el top 1% empírico. ¿Cómo calibrarían un umbral neutral para el PBS? (pista: necesitarían un modelo demográfico de **tres** poblaciones)
- Una región puede tener PBS alto sin barrido dentro de Santiago (y al revés). ¿Qué historia biológica produciría cada caso?

**Referencias:** Yi et al. 2010 (*Science*); Korunes & Samuk 2021 (*Mol Ecol Resour*, pixy).
