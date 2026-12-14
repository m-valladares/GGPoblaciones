# Taller 2: SweepFinder2 (SFS local)

**Día 5 · Modelo de estudio:** *Rattus rattus*, Santiago, cromosoma 9

> **Cómo leer este práctico**
> - Los bloques que dicen `bash` son **comandos**: se copian y se pegan en la terminal.
> - Los bloques dentro de un recuadro **Note** son **salidas de ejemplo**: **no se copian**.
> - Los comandos que empiezan con `#` dentro de un bloque son **de respaldo**: solo se usan si algo falla, quitando el `#`.
> - Cada bloque que genera archivos parte con `cd ~/Day05_Seleccion/Resultados`.

 ---

Continúen en `~/Day05_Seleccion/Resultados` con el ambiente activo. Este taller usa lo que hicieron en el Taller 1: `santiago_chr9.vcf.gz` copiado en `Resultados` (paso 1).

> **Sobre los tiempos:** el escaneo completo del cromosoma con SweepFinder2 tarda ~35 minutos. En clase lo vamos a **lanzar**, mirar cómo avanza mientras discutimos la grilla y las ventanas, **cancelarlo** y usar el resultado listo del respaldo.

## ¿En qué se diferencia de RAiSD?

RAiSD combina varias señales (diversidad, SFS y LD). SweepFinder2 (SF2) se basa **solo en el espectro de frecuencias alélicas (SFS)**.

- **La pregunta que hace SF2:** "¿la distribución de frecuencias alélicas en esta pequeña región se parece a la de todo el cromosoma, o se parece más a lo que deja un barrido?"
- **La señal:** un barrido selectivo distorsiona el SFS local. Crea un exceso de alelos raros y de alta frecuencia, y elimina la variabilidad de frecuencia intermedia.

SF2 compara dos modelos en cada punto del cromosoma: uno **neutral**, donde el SFS local es igual al del cromosoma completo, y uno **con barrido** cerca de ese punto. El resultado es un cociente de verosimilitudes (CLR, *composite likelihood ratio*): mientras más alto, más se parece la región a un barrido.

**¿Eso lo protege de la demografía?** En parte. Como el modelo nulo es el SFS de **todo el cromosoma**, la forma promedio que dejó la historia demográfica (por ejemplo, el cuello de botella) ya está incluida en el nulo: SF2 no busca regiones "raras" en términos absolutos, sino regiones que se apartan del resto del cromosoma de la forma en que lo hace un barrido. Pero hay dos límites:
- Un cuello de botella también aumenta la **varianza** entre regiones: por deriva, algunas se apartan del promedio sin selección, y el CLR puede ser alto igual. Por eso el umbral también se debería calibrar con simulaciones (sección 5).
- No protege de la **heterogeneidad local** que vimos en el Taller 1: regiones con poca recombinación o con selección de fondo, que tienen poca diversidad en todas las poblaciones. Incluir los sitios invariantes en el input le da más poder a SF2, y agregar las diferencias fijas con un grupo externo ayuda a controlar la variación en la tasa de mutación y la selección de fondo (Huber et al. 2016). Nuestro input solo tiene sitios polimórficos: por eso SF2 imprime `invar=0`.

## 1. Generación del input (formato de conteos)

SF2 no sabe leer archivos VCF. Necesita un formato simplificado que le diga, para cada sitio: "en la posición X, el alelo aparece en x de las n copias". El archivo tiene cuatro columnas:

| Columna | Contenido |
|---|---|
| `position` | posición en el cromosoma |
| `x` | copias del alelo contado (aquí, el **menor**) |
| `n` | total de copias con datos en ese sitio (14 si los 7 individuos tienen genotipo) |
| `folded` | `1` si el SFS es plegado, `0` si es desplegado |

Usamos el formato **plegado** (`folded = 1`), por la misma razón que en fastsimcoal2: la polarización (saber cuál alelo es el ancestral) no es segura.

Convertimos el VCF con el script auxiliar `vcf2sf2.sh`:

```bash
cd ~/Day05_Seleccion/Resultados
# Sintaxis: vcf2sf2.sh <VCF de entrada> <archivo de salida>
$S/vcf2sf2.sh santiago_chr9.vcf.gz input_santiago.sf2
```

Ábranlo con `cat $S/vcf2sf2.sh`: usa `bcftools` para contar los alelos de cada sitio y `awk` para quedarse con el menor. Con el cromosoma 9 tarda poco; con un genoma completo, con millones de SNPs, puede tardar bastante. ⏳ Si tarda más de 5 minutos, presionen `Ctrl + C` y copien el archivo listo:

```bash
cd ~/Day05_Seleccion/Resultados
# cp ../Data/respaldo/input_santiago.sf2 .
ls -lh input_santiago.sf2         # debe pesar unos MB
head -5 input_santiago.sf2
```

Cuando copiamos un archivo, el último argumento es el destino. El `.` significa "la carpeta donde estoy parado" (`~/Day05_Seleccion/Resultados`).

## 2. Calcular el espectro de fondo (el "modelo nulo")

Antes de buscar selección, necesitamos el "modelo nulo": ¿cómo se comportan, en promedio, las frecuencias alélicas en todo el cromosoma?

```bash
cd ~/Day05_Seleccion/Resultados
# -f: calcular el espectro de frecuencias (SFS) del cromosoma completo
# Sintaxis: SweepFinder2 -f <input> <espectro de salida>
SweepFinder2 -f input_santiago.sf2 Spectrum_Santiago.txt
cat Spectrum_Santiago.txt
```

Este paso es rápido: termina en unos segundos.

## 3. Ejecución del escaneo (CLR)

### 3.1 La grilla

Aquí hay una diferencia fundamental con RAiSD:

- **RAiSD** evalúa cada SNP.
- **SweepFinder2** evalúa una **grilla** de puntos a lo largo del cromosoma: en cada punto pone una "sonda" y pregunta si hay un barrido cerca.

La grilla se puede definir de dos formas:
- `-l N`: N puntos repartidos a lo largo del cromosoma.
- `-lg G`: un punto cada G pares de bases.

Usamos un punto cada 20 kb (`-lg 20000`):

```bash
cd ~/Day05_Seleccion/Resultados
# -lg: calcular el CLR en una grilla con un punto cada 20.000 pb
# Sintaxis: SweepFinder2 -lg <espaciado> <input> <espectro> <salida>
SweepFinder2 -lg 20000 input_santiago.sf2 Spectrum_Santiago.txt Output_SF2_Santiago.txt
head Output_SF2_Santiago.txt
```

Verán que avanza por el cromosoma, posición por posición. Déjenlo correr mientras leemos la sección 3.2. Cuando terminemos la discusión, **cancélenlo** con `Ctrl + C`. El archivo que quedó tiene solo el tramo que alcanzó a recorrer, así que hay que reemplazarlo por el resultado completo, que ya está calculado. Este paso **sí** se corre:

```bash
cd ~/Day05_Seleccion/Resultados
if [ -s ../Data/respaldo/Output_SF2_Santiago.txt ]; then
  cp ../Data/respaldo/Output_SF2_Santiago.txt .
else
  echo "No encontré el respaldo de SF2: avisen al instructor"
fi
wc -l Output_SF2_Santiago.txt        # ~4.835 líneas: 96,7 Mb / 20 kb
head Output_SF2_Santiago.txt
```

Si `wc -l` da unos cientos de líneas en vez de ~4.800, siguen con su corrida cancelada: el top 1% quedaría en 2 o 3 puntos y no encontrarían genes.

¿Cuánto alcanzó a recorrer su corrida antes de cancelarla? Con esa velocidad, ¿cuánto tardaría el genoma completo de la rata (~2,8 Gb)?

### 3.2 ¿Por qué importa la grilla?

**La señal de un barrido se extiende por desequilibrio de ligamiento (LD).** En *Rattus rattus*, como en muchos mamíferos, el LD decae rápido: la señal fuerte de un barrido rara vez se extiende más allá de 5–10 kb a cada lado del sitio seleccionado.

Una opción frecuente es `-l 1000`: 1.000 puntos en todo el cromosoma. Parece mucho, pero hagamos la cuenta para el cromosoma 9:

- Largo del cromosoma 9: ~96,7 Mb.
- Con 1.000 puntos: 96.700.000 / 1.000 = **un punto cada ~97 kb**.
- Si la señal de un barrido abarca ±10 kb, cada punto "ve" 20 kb y **quedan ~77 kb sin evaluar entre puntos**. La mayor parte del cromosoma no se revisa.

Con un punto cada 20 kb y ventanas de ±10 kb, cubrimos el cromosoma de forma continua. Si quisieran más resolución (un punto cada 2 kb), el comando sería `-lg 2000`: 10 veces más puntos y 10 veces más tiempo, pero permite usar ventanas más estrechas y precisar mejor el gen responsable.

## 4. Procesamiento y definición de ventanas

El archivo de salida tiene tres columnas: `location` (posición del punto de la grilla), `LR` (el CLR) y `alpha` (la fuerza estimada del barrido). Nos interesan los puntos con el CLR más alto.

Pero aquí surge un problema biológico: SF2 nos dice "hay una señal fuerte en la posición 50.000", pero como evaluamos puntos de una grilla, el gen responsable podría no estar exactamente ahí, sino **cerca**, arrastrado por el LD. Por eso, alrededor de cada punto candidato tomamos una **ventana**, y probaremos dos tamaños.

### 4.1 Top 1% de los puntos

```bash
cd ~/Day05_Seleccion/Resultados
# 1. Ordenar por CLR (columna 2) de mayor a menor, sin el encabezado
sort -k2,2gr Output_SF2_Santiago.txt | grep -v location > sf2_ordenado.txt

# 2. Calcular dinámicamente el top 1%
TOTAL=$(wc -l < sf2_ordenado.txt)
N1=$(( TOTAL / 100 ))
echo "Puntos evaluados: $TOTAL. Top 1% = $N1 puntos"
head -3 sf2_ordenado.txt             # los tres puntos con el CLR más alto
```

> [!NOTE]
> ```text
> Puntos evaluados: 4835. Top 1% = 48 puntos
> 62736430.538271 2025.733073     1.070148e-06
> 62696420.173769 2016.506222     1.127833e-06
> 62756435.720521 2015.323274     1.047643e-06
> ```

En la prueba del taller, los tres puntos más altos están juntos, en ~62,7 Mb: un solo pico que la grilla de 20 kb muestrea varias veces. Los 48 puntos del top 1% no son 48 regiones independientes.

### 4.2 Escenario 1: búsqueda estricta (±2 kb)

Asumimos que la señal está muy cerca del gen:

```bash
cd ~/Day05_Seleccion/Resultados
# BED con ventana pequeña (punto ± 2.000 pb). NC_046162.1 es el cromosoma 9 de R. rattus
head -n $N1 sf2_ordenado.txt | \
  awk -v OFS='\t' '{s = int($1) - 2000; if (s < 0) s = 0; print "NC_046162.1", s, int($1) + 2000, $2}' > top1_sf2_estricto.bed

bedtools intersect -a top1_sf2_estricto.bed -b ../Data/CDS_genes_chr9.bed -wb > sf2_hits_estricto.txt
echo "Genes encontrados (criterio estricto):"
cut -f 8 sf2_hits_estricto.txt | sort -u | wc -l
```

> [!NOTE]
> ```text
> Genes encontrados (criterio estricto):
> 18
> ```

El `if (s < 0) s = 0` evita coordenadas negativas cuando el punto está a menos de 2 kb del inicio del cromosoma.

### 4.3 Escenario 2: búsqueda amplia (±10 kb)

La señal de selección decae a medida que nos alejamos del sitio seleccionado, por la recombinación. Con ±10 kb cubrimos el alcance típico del LD en rata y, con nuestra grilla de 20 kb, no dejamos huecos entre puntos:

```bash
cd ~/Day05_Seleccion/Resultados
head -n $N1 sf2_ordenado.txt | \
  awk -v OFS='\t' '{s = int($1) - 10000; if (s < 0) s = 0; print "NC_046162.1", s, int($1) + 10000, $2}' > top1_sf2.bed

bedtools intersect -a top1_sf2.bed -b ../Data/CDS_genes_chr9.bed -wb > sf2_hits.txt
cut -f 8 sf2_hits.txt | sort -u > genes_candidatos_sf2.txt

echo "------------------------------------------------------"
echo "Genes encontrados (criterio amplio):"
wc -l < genes_candidatos_sf2.txt
echo "------------------------------------------------------"
echo "Primeros candidatos de SweepFinder2:"
head genes_candidatos_sf2.txt
```

> [!NOTE]
> ```text
> Genes encontrados (criterio amplio):
> 30
> Primeros candidatos de SweepFinder2:
> Adprm
> Bfar
> Bmerb1
> Fn3k
> Fn3krp
> ...
> ```

Con la ventana amplia aparecieron 12 genes más que con la estricta.

Esta es la lista que se usa en la comparación de métodos (Taller 4).

```bash
cd ~/Day05_Seleccion/Resultados
Rscript $S/plot_manhattan.R sf2 Output_SF2_Santiago.txt
```

> [!NOTE]
> ```text
> SF2: 4835 puntos | top 1% = 1367.587 (49 puntos sobre el umbral)
> Listo: Manhattan_SF2.png
> ```

> [!WARNING]
> **Con varios cromosomas.** El input de SF2 no tiene columna de cromosoma: con un genoma completo hay que generar un input y un escaneo **por cromosoma**, y después juntar las salidas agregando el nombre del cromosoma. Para el Manhattan, igual que en el Taller 1, se usa la posición acumulada.

**Para recordar:**
- El tamaño de la ventana es una decisión: más estrecha da más precisión sobre el gen, pero puede dejar fuera el gen responsable; más amplia lo captura, pero arrastra genes vecinos que no tienen nada que ver.
- La grilla y la ventana van juntas: si la ventana es más estrecha que la mitad del espaciado de la grilla, quedan regiones sin evaluar.

## 5. El umbral

Aquí usamos el top 1% empírico. Ya saben por qué no basta (Taller 1, sección 2). Como ejercicio, calibren el umbral de SF2 igual que el de RAiSD:

1. Conviertan cada simulación de `sims/` con `vcf2sf2.sh`.
2. Corran SF2 sobre cada una, con el espectro de fondo **de esa simulación** (paso 2 aplicado a la simulación).
3. Tomen el CLR máximo de cada réplica y calculen su percentil 95.

**Preguntas:**
- ¿Cuántos genes más encontraron con la ventana amplia que con la estricta? ¿Cuántos de esos extra creen que son reales?
- ¿Los picos de SF2 coinciden con los de RAiSD? ¿Por qué podrían no coincidir, si SF2 usa solo el SFS y RAiSD también usa el LD?
- ¿Qué pasaría con los candidatos si usaran una grilla de 100 kb en vez de 20 kb?

**Referencias:** DeGiorgio et al. 2016 (*Bioinformatics*, SweepFinder2); Nielsen et al. 2005 (*Genome Res*, SweepFinder); Huber et al. 2016 (*Mol Ecol*, sitios invariantes y selección de fondo).
