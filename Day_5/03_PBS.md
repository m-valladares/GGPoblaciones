# Taller 3: ¿Qué cambió solo en Santiago? PBS con pixy

**Día 5 · Modelo de estudio:** *Rattus rattus*, Santiago frente a Brasil y Madre de Dios, cromosoma 9 (primeros 20 Mb)

RAiSD y SweepFinder2 miran **dentro** de Santiago. Ahora preguntamos algo distinto: **¿qué regiones se diferenciaron solo en Santiago**, y no en las otras poblaciones?

> **Cómo leer este práctico**
> - Los bloques que dicen `bash` son **comandos**: se copian y se pegan en la terminal.
> - Los bloques dentro de un recuadro **Note** son **salidas de ejemplo**: **no se copian**.
> - Los comandos que empiezan con `#` dentro de un bloque son **de respaldo**: solo se usan si algo falla, quitando el `#`.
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

> [!IMPORTANT]
> **¿Qué es un sitio invariante?**
>
> **Cómo se determina un SNP.** En cada posición, el programa de llamado de variantes mira las lecturas alineadas que la cubren, qué base trae cada una y con qué calidad, y calcula para cada individuo qué genotipo es más probable: 0/0 (como la referencia), 0/1 o 1/1. Si 2 de 10 lecturas dicen T donde la referencia dice C, el modelo pondera si es un heterocigoto o un error de secuenciación. Un sitio se reporta como variante si al menos un individuo tiene, con suficiente respaldo, un alelo distinto de la referencia.
>
> **Un sitio invariante** es una posición **con datos** donde **todos los individuos de la muestra tienen el mismo alelo**. Tres matices:
> - **No siempre es igual a la referencia.** Si todas las ratas son 1/1, el VCF trae ALT = T porque difieren de la referencia, pero en la muestra no hay variación. Para la diversidad ese sitio es invariante: es una diferencia fija con la referencia, no un polimorfismo.
> - **Depende de la población.** Un sitio puede ser polimórfico en Santiago e invariante en Brasil.
> - **Invariante no es lo mismo que faltante.** Invariante: hay datos y todos son iguales, y cuenta en el denominador. Faltante: no hay datos (repeticiones, baja cobertura, filtros), y no cuenta en nada. Un VCF normal no distingue estos dos casos, porque solo trae las variantes; este VCF sí, porque trae los invariantes con ALT = ".".
>
> **Por qué importa:** π = diferencias entre pares de secuencias / **sitios con datos**. Sin los invariantes, el denominador serían solo los SNPs y π saldría inflado; usando el largo completo de la ventana, π saldría subestimado donde faltan datos. Es el mismo problema de la clase 0 del SFS en fastsimcoal2 (Día 4) y del `invar=0` en SweepFinder2 (Taller 2).

## 3. Correr pixy

Antes de correrlo hay que preparar el VCF. pixy, al partir, actualiza la fecha del índice (`.tbi`) del VCF, y eso solo se puede hacer si el índice es de uno. El VCF y su índice están en `Data/`, que es del instructor, así que dejamos en `Resultados` un **enlace** al VCF (no ocupa espacio) y una **copia** del índice (pesa unos KB):

```bash
cd ~/Day05_Seleccion/Resultados
ln -sf ../Data/allsites_chr9_20Mb.vcf.gz .
rm -f allsites_chr9_20Mb.vcf.gz.tbi
cp ../Data/allsites_chr9_20Mb.vcf.gz.tbi .
ls -l allsites_chr9_20Mb.vcf.gz*
```

El primero debe aparecer como enlace (`->`), y el `.tbi` como archivo propio. Si se saltan este paso, pixy termina con `PermissionError: [Errno 13] Permission denied`.

```bash
cd ~/Day05_Seleccion/Resultados
# --stats: qué calcular (diversidad π y Fst)
# --populations: archivo con muestra y población
# --window_size: tamaño de las ventanas, en pb
# --output_folder / --output_prefix: dónde y con qué nombre guardar (pixy 2 exige la carpeta)
pixy --stats pi fst \
     --vcf allsites_chr9_20Mb.vcf.gz \
     --populations ../Data/popmap.txt \
     --window_size 50000 \
     --n_cores 1 \
     --output_folder . \
     --output_prefix chr9
ls -l chr9_*
```

> [!TIP]
> Si pixy falla con un mensaje corto, agreguen `--debug` al final del comando: pixy oculta el detalle del error a menos que se lo pidan.

pixy tarda unos 4 minutos (en la prueba del taller, 4 min 16 s). ⏳ Si pasan más de 10, cancélenlo con `Ctrl + C` y copien los resultados listos:

```bash
cd ~/Day05_Seleccion/Resultados
# cp ../Data/respaldo/chr9_fst.txt ../Data/respaldo/chr9_pi.txt .
```

Ventanas de 50 kb: con 5–7 individuos por población, ventanas más chicas dan Fst muy ruidosas.

## 4. Calcular PBS

Para el PBS hay que elegir dos poblaciones de comparación. Primero veamos qué tan distintas son las poblaciones entre sí, con la Fst promedio de cada par en los 20 Mb:

```bash
cd ~/Day05_Seleccion/Resultados
awk -F'\t' 'NR > 1 && $6 != "NA" {par = $1 "-" $2; s[par] += $6; n[par]++}
     END {for (p in s) printf "%-24s %.3f\n", p, s[p]/n[p]}' chr9_fst.txt | sort -k2,2g
```

> [!NOTE]
> ```text
> argentina-santiago       0.116
> brasil-santiago          0.133
> brasil-argentina         0.145
> madrededios-santiago     0.193
> argentina-madrededios    0.218
> brasil-madrededios       0.227
> ```

Argentina es la población más cercana a Santiago. Si la usamos como comparación, lo que Santiago y Argentina comparten se resta y no se ve. Usamos Brasil y Madre de Dios. Fíjense en que Brasil tampoco está lejos: el PBS mide el cambio propio de Santiago **respecto de estas dos**. Si eligieran otro par de comparación, los candidatos cambiarían.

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
awk -F'\t' -v w=$W 'NR > 1 && $4 == w && $1 != "argentina" && $2 != "argentina" {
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

En el Manhattan verán valores **negativos**. Una rama no puede medir menos que cero, pero con pocos individuos el estimador de Fst tiene ruido, y cuando la rama de Santiago es muy corta (Santiago casi igual a las otras dos), la cuenta puede dar levemente negativa. Se interpretan como "nada propio de Santiago".

## 5. Ventanas candidatas y genes

Con ventanas de 50 kb en 20 Mb hay ~400 ventanas, así que el top 1% son solo 4: demasiado pocas para comparar con otros métodos. Aquí usamos el **top 5%** (~20 ventanas). La línea roja del Manhattan sigue marcando el 1%.

```bash
cd ~/Day05_Seleccion/Resultados
sort -k4,4gr pbs_santiago.tsv | grep -v window > pbs_ordenado.tsv
TOTALW=$(wc -l < pbs_ordenado.tsv); N5=$(( TOTALW / 20 ))
echo "Ventanas: $TOTALW. Top 5% = $N5 ventanas"
head -n $N5 pbs_ordenado.tsv | awk -v OFS='\t' '{print $1, $2-1, $3, $4}' > top5_pbs.bed
bedtools intersect -a top5_pbs.bed -b ../Data/CDS_genes_chr9.bed -wb > pbs_hits.txt
cut -f 8 pbs_hits.txt | sort -u > genes_candidatos_pbs.txt
wc -l genes_candidatos_pbs.txt
```

**El pico de RAiSD en 9,9 Mb.** En el Taller 1 vimos que es una región de baja diversidad en **todas** las poblaciones. ¿Qué PBS tiene?

```bash
cd ~/Day05_Seleccion/Resultados
awk '$2 >= 9850001 && $2 <= 9950001' pbs_santiago.tsv
```

**Preguntas:**
- El pico de 9,9 Mb tiene μ alto en RAiSD y PBS cercano a 0. ¿Qué significa?
- ¿Las ventanas con PBS alto coinciden con los picos de RAiSD en los mismos 20 Mb?
- Aquí también usamos un porcentaje empírico (el top 5%). ¿Cómo calibrarían un umbral neutral para el PBS? (pista: necesitarían un modelo demográfico de **tres** poblaciones)
- Una región puede tener PBS alto sin barrido dentro de Santiago (y al revés). ¿Qué historia biológica produciría cada caso?

**Referencias:** Yi et al. 2010 (*Science*); Korunes & Samuk 2021 (*Mol Ecol Resour*, pixy).
