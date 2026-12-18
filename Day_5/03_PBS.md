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

> [!NOTE]
> ```text
> 16222082 .
>  990858 T
>  986521 A
>  743405 G
> ```

La gran mayoría de los sitios tienen ALT = "." (invariantes): unos 16 millones, contra menos de un millón por cada base alternativa.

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

> [!NOTE]
> ```text
> [pixy] Data set contains 4 populations, 1 chromosome(s), and 26 sample(s)
> [pixy] Window size: 50000 bp
> ...
> [pixy] All calculations complete!
> [pixy] Time elapsed: 00:04:15
> -rw-r----- 1 ... 167359 ... chr9_fst.txt
> -rw-r----- 1 ... 134073 ... chr9_pi.txt
> ```

pixy tarda unos 4 minutos (en la prueba del taller, 4 min 15 s), y la mayor parte del tiempo no muestra nada: es normal. ⏳ Si pasan más de 10, cancélenlo con `Ctrl + C` y copien los resultados listos:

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

> [!NOTE]
> ```text
> pop1    pop2    chromosome      window_pos_1    window_pos_2    avg_wc_fst      no_snps
> brasil  argentina       NC_046162.1     1       50000   -0.014606122796791      440
> brasil  madrededios     NC_046162.1     1       50000   0.023117592369102       440
> brasil  santiago        NC_046162.1     1       50000   0.0057530309213887      440
> ```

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

> [!NOTE]
> ```text
> brasil  madrededios     NC_046162.1     1000001 1050000 0.15533017168032        685
> brasil  santiago        NC_046162.1     1000001 1050000 0.12498912373964        685
> madrededios     santiago        NC_046162.1     1000001 1050000 0.1089184752318 685
> brasil-madrededios     Fst =  0.1553   T =  0.1688
> brasil-santiago        Fst =  0.1250   T =  0.1335
> madrededios-santiago   Fst =  0.1089   T =  0.1153
>
> PBS Santiago = (0.1335 + 0.1153 - 0.1688) / 2 = 0.0400
> ```

En esta ventana la rama de Santiago mide 0,04: es corta, porque Santiago está más cerca de Brasil y de Madre de Dios (T = 0,13 y 0,12) que ellas entre sí (T = 0,17). Nada propio de Santiago aquí.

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

> [!NOTE]
> ```text
> Ventanas con PBS: 400 | top 1% = 0.4612
> chr     window_pos_1    window_pos_2    PBS
> NC_046162.1     1       50000   -0.007498632158133709
> NC_046162.1     50001   100000  -0.004663612411345887
> ...
> NC_046162.1     1000001 1050000 0.040014428316101844
> PBS: 400 puntos | top 1% = 0.461 (4 puntos sobre el umbral)
> Listo: Manhattan_PBS.png
> ```

El script da 0,0400 en la ventana 1.000.001, igual que a mano.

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

> [!NOTE]
> ```text
> Ventanas: 400. Top 5% = 20 ventanas
> 9 genes_candidatos_pbs.txt
> ```

Las 20 ventanas del top 5% tocan 9 genes. Esta lista se cruza con las de RAiSD y SweepFinder2 en el Taller 4.

**El pico de RAiSD en 9,9 Mb.** En el Taller 1 vimos que es una región de baja diversidad en **todas** las poblaciones. ¿Qué PBS tiene?

```bash
cd ~/Day05_Seleccion/Resultados
awk '$2 >= 9850001 && $2 <= 9950001' pbs_santiago.tsv
```

> [!NOTE]
> ```text
> NC_046162.1     9850001 9900000 0.02461199443058426
> NC_046162.1     9900001 9950000 -0.0008675064234485372
> NC_046162.1     9950001 10000000        0.008637366020527754
> ```

Las tres ventanas tienen PBS entre −0,001 y 0,025, muy lejos del umbral del 1% (0,46).

Para comparar con RAiSD, miren dónde caen las ventanas más altas del PBS (en Mb):

```bash
cd ~/Day05_Seleccion/Resultados
head -5 pbs_ordenado.tsv | awk '{printf "%.2f-%.2f Mb   PBS = %.3f\n", ($2-1)/1e6, $3/1e6, $4}'
```

## 6. Preguntas

**1. El pico de 9,9 Mb tiene μ alto en RAiSD y PBS cercano a 0. ¿Qué significa?**

<details>
<summary><b>Ver respuesta</b></summary>

Que lo que RAiSD ve en 9,9 Mb **no es propio de Santiago**. Un PBS cercano a 0 dice que en esa región Santiago no se diferenció de Brasil ni de Madre de Dios más que en el resto del cromosoma. Calza con lo que mostró el diagnóstico del Taller 1: en esa región todas las poblaciones tienen pocos SNPs, y por eso la ventana de RAiSD se estira y μ sube. Hay tres explicaciones posibles, que el PBS no distingue entre sí: un barrido antiguo, anterior a la separación de las poblaciones (todas heredaron la misma baja diversidad); selección de fondo en una región de baja recombinación, que reduce la diversidad en todas partes; o un problema técnico, como una zona repetitiva donde se mapea mal y se filtran muchos sitios. Ninguna de las tres es adaptación local de Santiago.

</details>

**2. ¿Las ventanas con PBS alto coinciden con los picos de RAiSD en los mismos 20 Mb?**

<details>
<summary><b>Ver respuesta</b></summary>

Compárenlo con el último comando de la sección 5. Los dos picos de RAiSD que miramos en el Taller 1 están en 0,79 Mb (el más alto) y en 9,9 Mb, y ya vimos que el de 9,9 Mb tiene PBS cercano a 0. Lo esperable es que coincidan poco, porque miden cosas distintas: RAiSD busca huellas de un barrido **dentro** de Santiago (baja diversidad, frecuencias extremas, LD), venga de donde venga, y el PBS busca diferenciación **solo** de Santiago. Una región que coincide en los dos es un candidato más fuerte, y eso es justamente lo que el Taller 4 revisa gen por gen.

</details>

**3. Aquí también usamos un porcentaje empírico (el top 5%). ¿Cómo calibrarían un umbral neutral para el PBS?** (pista: necesitarían un modelo demográfico de **tres** poblaciones)

<details>
<summary><b>Ver respuesta</b></summary>

Igual que con RAiSD, pero con tres poblaciones a la vez:

1. **Ajustar un modelo de tres poblaciones** con fastsimcoal2 sobre el SFS conjunto (3D) de Santiago, Brasil y Madre de Dios: tiempos de separación, tamaños, el cuello de botella de la introducción en Santiago y la migración entre ellas.
2. **Simular con msprime** muchas regiones con los parámetros estimados, con recombinación y el mismo tamaño de muestra que los datos (7, 7 y 7).
3. **Calcular el PBS** en ventanas de 50 kb en las simulaciones, con el mismo estimador de Fst (Weir y Cockerham), y tomar el P99 o el P95 del máximo, como en el Taller 1.

Importa porque la demografía mueve todo el PBS: el cuello de botella de Santiago alarga su rama en **todo** el genoma, así que un PBS de 0,4 puede ser alto o normal según el modelo. El top 5% empírico no sabe eso, y siempre entrega 20 ventanas, haya selección o no.

</details>

**4. Una región puede tener PBS alto sin barrido dentro de Santiago (y al revés). ¿Qué historia biológica produciría cada caso?**

<details>
<summary><b>Ver respuesta</b></summary>

**PBS alto sin barrido.** Las frecuencias de Santiago cambiaron, pero sin dejar un haplotipo dominante:
- **Barrido suave o incompleto:** la selección actuó sobre variación que ya existía, o el alelo aún no se fija. Las frecuencias cambian, pero quedan varios haplotipos.
- **Selección poligénica:** muchos alelos de efecto pequeño cambian un poco de frecuencia cada uno.
- **Barrido antiguo ya erosionado:** la recombinación borra la huella de haplotipo (lo que ve RAiSD) más rápido que la diferencia de frecuencias (lo que ve la Fst).
- **Sin selección:** deriva fuerte en ese locus durante el cuello de botella de la introducción, o flujo génico hacia Santiago desde otra fuente.

**Barrido sin PBS alto.** Santiago tiene la huella, pero no se diferencia de las otras dos:
- **Barrido compartido:** ocurrió antes de que las poblaciones se separaran, y todas lo heredaron (como podría ser el caso de 9,9 Mb).
- **Barridos paralelos:** el mismo alelo fue seleccionado en las tres poblaciones, por ejemplo por una presión común de vivir junto a los humanos.
- **El alelo ya era frecuente en Brasil y Madre de Dios:** el barrido en Santiago lo lleva a la fijación, pero las frecuencias terminan parecidas en las tres.

</details>

**Referencias:** Yi et al. 2010 (*Science*); Korunes & Samuk 2021 (*Mol Ecol Resour*, pixy).
