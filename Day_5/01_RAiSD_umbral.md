# Taller 1: Barridos selectivos con RAiSD y umbral neutral por simulación

**Día 5 (mañana) · Modelo de estudio:** *Rattus rattus*, Santiago, cromosoma 9

**Objetivos:**
1. Detectar barridos selectivos con RAiSD.
2. Ver por qué el **top 1% empírico** no basta en una población fundadora.
3. Calcular un **umbral neutral** simulando datos con la demografía que ustedes estimaron ayer con fastsimcoal2.

> **Cómo leer este práctico**
> - Los bloques que dicen `bash` son **comandos**: se copian y se pegan en la terminal.
> - Los bloques dentro de un recuadro **Note** son **salidas de ejemplo**: **no se copian**, son para comparar con lo que les salga.
> - Los comandos que empiezan con `#` dentro de un bloque son **de respaldo**: solo se usan si algo falla, quitando el `#`.
> - Cada bloque que genera archivos parte con `cd ~/Day05_Seleccion/Resultados`. La carpeta `Data/` es del instructor y es de **solo lectura**.
> - Si después de un comando aparece `Broken pipe` o `write error`, no es un error de sus datos: ocurre cuando `head` ya tiene sus líneas y cierra la conexión antes de que el comando anterior termine de escribir. Pueden ignorarlo.

 ---

Trabajarán con datos de *Rattus rattus* (rata negra), una de las especies invasoras más exitosas del mundo. Su genoma completo es enorme (~2,8 Gb). Para que el práctico sea viable en tiempo real, nos centraremos en el **cromosoma 9** de la población de Santiago, donde buscaremos "huellas" de adaptación reciente.

## 0. Inicio de sesión y ambiente

Antes de empezar hay que salir del nodo de acceso (login) y pedir un nodo de cómputo, para no saturar el servidor que comparten todos los usuarios del NLHPC:

```bash
srun -p mi100 --reservation=mi100_genom --pty --mem=4G -n 1 -c 1 --time=03:00:00 /bin/bash
```

Esperen a que el prompt cambie de `leftraru` a un nodo (`gn0XX`) y activen el ambiente:

```bash
module load miniconda3
eval "$(conda shell.bash hook)"
conda activate /home/courses/student26/bin_taller/env_ggp
export LANG=C.UTF-8
S=/home/courses/student26/bin_taller/scripts

mkdir -p ~/Day05_Seleccion/Resultados
cd ~/Day05_Seleccion
ln -s /home/courses/student26/Day05_Seleccion/Data Data
cd ~/Day05_Seleccion/Resultados
ls -l ../Data/
```

Deberían ver:
- `santiago_chr9.vcf.gz`: los 7 individuos de Santiago, cromosoma 9 (Talleres 1 y 2).
- `dataset_taller_chr9.vcf.gz` y `allsites_chr9_20Mb.vcf.gz`: las cuatro poblaciones, para el PBS (Taller 3).
- `CDS_genes_chr9.bed`: coordenadas de las regiones codificantes y el nombre de su gen.
- `popmap.txt`: población de cada individuo.

> [!NOTE]
> **Filtros de estos datos.** SNPs bialélicos, QUAL > 30, menos de 10 % de genotipos faltantes y profundidad total por sitio de hasta 2 veces la media (para sacar regiones duplicadas). **Sin** filtro de frecuencia (MAF), de Hardy-Weinberg ni poda por desequilibrio de ligamiento: las variantes raras, los desvíos de frecuencia y el LD son justamente las señales que buscan estos métodos. En el VCF de Santiago solo quedan los sitios que varían en Santiago (739.175). Son genomas a baja cobertura (3–4× en Santiago), con los genotipos llamados por bcftools: lo discutimos en el práctico de ROH (Día 3, sección 2).

## 1. RAiSD sobre los datos reales

**¿Qué hace este programa?** A diferencia de otros métodos que buscan una sola señal, RAiSD calcula un estadístico compuesto (μ) que busca la "tormenta perfecta" de un barrido selectivo (*selective sweep*):

1. **Reducción de variabilidad (valle de diversidad):** como todos descienden del mismo cromosoma "ganador", la diversidad baja drásticamente cerca del sitio seleccionado. *¿Todos los individuos se parecen mucho en esta zona?*
2. **Desviación del SFS:** a los costados aparecen muchas mutaciones nuevas y raras mientras la región se recupera del barrido, además de variantes de alta frecuencia que viajaron junto al alelo ganador. *¿Hay un exceso de variantes raras (muchos singletons)?*
3. **Desequilibrio de ligamiento (LD):** se forman bloques largos de variantes que se heredan juntas más de lo esperado, a cada lado del sitio seleccionado, pero no **entre** los dos lados (la recombinación los separó). *¿Hay bloques de variantes que siempre aparecen juntas?*

RAiSD recorre el cromosoma con una ventana de 50 SNPs y calcula μ en cada posición. Mientras más alto μ, más se parece la región a un barrido.

> [!IMPORTANT]
> **La ventana se define en SNPs, no en pares de bases** (opción `-w`, 50 por defecto). Donde los SNPs son densos, 50 SNPs ocupan pocas kb; donde hay pocos SNPs, porque faltan datos o porque la diversidad es baja, la misma ventana puede abarcar cientos de kb. Como uno de los componentes de μ crece con el ancho físico de la ventana, **una ventana demasiado ancha puede inflar μ sin que haya barrido**. El tamaño de la ventana es una decisión del análisis, no un detalle: hay que elegirlo según la densidad de SNPs y revisar qué ancho tienen las ventanas de los picos. Lo veremos con datos en la sección 2.5.

```bash
cd ~/Day05_Seleccion/Resultados
cp ../Data/santiago_chr9.vcf.gz .

# 1. Descomprimir el VCF (RAiSD requiere texto plano)
gunzip -c santiago_chr9.vcf.gz > santiago_chr9.vcf

# 2. Ejecutar RAiSD
# -n: nombre de la corrida (aparece en los archivos de salida)
# -I: archivo de entrada
# -f: forzar la sobrescritura si ya existe una corrida con ese nombre
RAiSD -n SANTIAGO -I santiago_chr9.vcf -f
```

RAiSD es muy rápido: tarda unos segundos. ⏳ Si tarda más de 5 minutos, presionen `Ctrl + C` y copien el resultado listo. El comando está con `#` para que no se ejecute por error si copian el bloque entero; quítenlo solo si lo necesitan:

```bash
cd ~/Day05_Seleccion/Resultados
# cp ../Data/respaldo/RAiSD_Report.SANTIAGO .
```

RAiSD crea dos archivos:

```bash
cd ~/Day05_Seleccion/Resultados
ls RAiSD_*SANTIAGO*
head -4 RAiSD_Report.SANTIAGO
```

> [!NOTE]
> ```text
> // NC_046162.1
> 51521   2.615e+01
> 51884   2.596e+01
> ```

La primera línea dice el cromosoma; después, cada línea es una **posición** y su **μ**.

### 1.1 Top 1% empírico

RAiSD le asigna un puntaje (μ) a cada posición: mientras más alto, más se parece la región a un barrido. La forma más común de elegir candidatos es un **enfoque empírico**: asumir que el 1% de las posiciones con el μ más alto son las candidatas a selección. (En la sección 2 veremos por qué esto no basta, y cómo corregirlo con simulaciones.)

Este bloque hace tres cosas:
1. Limpia el reporte de RAiSD y lo deja como tabla.
2. Ordena las posiciones de mayor a menor μ.
3. Calcula cuántas posiciones corresponden al 1% superior y las guarda en un archivo `.bed`.

```bash
cd ~/Day05_Seleccion/Resultados
# Pasamos el reporte a una tabla: cromosoma, posición, μ
awk '/^\/\// {CHR=$2; next} {print CHR, $1, $NF}' OFS='\t' RAiSD_Report.SANTIAGO > raisd.tsv
sort -k3,3gr raisd.tsv > raisd_ordenado.tsv

TOTAL=$(wc -l < raisd_ordenado.tsv)
N1=$(( TOTAL / 100 ))
echo "Analizando $TOTAL posiciones. Top 1% = $N1 posiciones"
head -n $N1 raisd_ordenado.tsv | awk -v OFS='\t' '{print $1, int($2)-1, int($2), $3}' > top1_raisd.bed
TOP1=$(tail -n 1 top1_raisd.bed | cut -f4)
echo "μ mínimo dentro del top 1%: $TOP1"
```

**¿Qué significa calcular el top 1% "dinámicamente"?** En biología no existe un número mágico de SNPs bajo selección. En lugar de decir "tomaremos los 100 mejores", usamos un porcentaje:

- Si el archivo tiene 1.000 posiciones, el top 1% son 10.
- Si tiene 1 millón, el top 1% son 10.000.

El código lo hace solo: cuenta las líneas del resultado (`wc -l`) y divide por 100. Así funciona igual para *Rattus*, *Orestias* o *Nothofagus*, sin importar cuántos datos tengan.

**Nota técnica: el formato BED.** Para cruzar datos genómicos se usa el estándar BED: un archivo de texto con 3 columnas obligatorias (cromosoma, inicio y fin) y, opcionalmente, más columnas (aquí agregamos el μ).

> ⚠️ **Ojo con las coordenadas:** el formato BED es *0-based* (cuenta desde 0) y el VCF es *1-based* (cuenta desde 1). Por eso en el código restamos 1 a la posición de inicio (`int($2)-1`).

## 2. ¿Por qué el top 1% no basta?

Piénsenlo así: **si el cromosoma fuera completamente neutral, el top 1% igual entregaría 1% de "candidatos".** El percentil empírico **ordena** las regiones, pero no dice si hay selección.

En una población fundadora el problema es peor. Un cuello de botella aumenta la varianza entre regiones: por deriva, algunas pierden casi toda su diversidad y quedan con un SFS y un LD que **se parecen a un barrido** sin que haya habido selección. (Vimos un ejemplo en el Día 3: las regiones casi fijas de Madre de Dios.)

La solución es preguntar: **¿qué valores de μ produce la demografía sola, sin selección?** Para eso simulamos regiones neutrales con la historia que estimaron ayer y les corremos RAiSD. Lo que salga es la distribución de μ "esperable por azar".

### 2.1 Los parámetros de la demografía

Para simular datos "como los de Santiago, pero sin selección", necesitamos una historia demográfica: cuántos individuos había, cuándo hubo un cuello de botella, de qué tamaño y por cuánto tiempo. Esa historia ya la tienen: es la que estimaron ayer con fastsimcoal2. Usaremos la **mejor réplica del modelo BOT1 de Santiago**, porque fue el modelo que ganó por AIC.

Revisen que exista:

```bash
ls ~/Day04_fsc/fsc_taller/Santiago_BOT1/Santiago_BOT1.bestlhoods
```

Si el archivo existe, sigan con el bloque de la variable `BEST`. **Solo si no existe**, es porque todavía no corrieron el resumen de las réplicas (Día 4, sección 4.3). En ese caso, quiten el `#` de las líneas que correspondan:

```bash
# Opción 1: correr el resumen de las réplicas del Día 4
# cd ~/Day04_fsc/fsc_taller && python $S/resumen_fsc.py Santiago CONST BOT1 && cd ~/Day05_Seleccion/Resultados

# Opción 2: si sus réplicas no terminaron, usar el respaldo
# mkdir -p ~/Day04_fsc/fsc_taller/Santiago_BOT1
# cp ../Data/respaldo/Santiago_BOT1.bestlhoods ~/Day04_fsc/fsc_taller/Santiago_BOT1/
```

Guardemos la ruta en una variable para no escribirla cada vez, y miremos el archivo:

```bash
cd ~/Day05_Seleccion/Resultados
BEST=~/Day04_fsc/fsc_taller/Santiago_BOT1/Santiago_BOT1.bestlhoods
cat $BEST
```

Cada columna es un parámetro que estimaron (NANC, NCUR, NBOT, TBOT, LBOT, TEND). El simulador los va a usar tal cual.

### 2.2 Una réplica a mano

Antes de simular 50 regiones, hagamos **una** y miremos qué pasa en cada paso.

**Paso 1: simular una región neutral.**

```bash
cd ~/Day05_Seleccion/Resultados
python $S/umbral_neutral.py simular $BEST 1 sims_prueba
```

> [!NOTE]
> ```text
> Modelo BOT1 (diploides): NCUR=1,099,810  NBOT=15,111  NANC=216,564  TBOT=16465 gen  TEND=16482 gen  mu=2.96e-09
>   réplica 1/1: 17,033 SNPs
> ```

(Sus números pueden ser otros: son sus parámetros.)

**¿Qué hace `umbral_neutral.py simular`?** Usa **msprime**, un simulador coalescente: igual que fastsimcoal2, genera la genealogía de las muestras **hacia el pasado**, desde el presente hasta el ancestro común. La diferencia es que aquí no estimamos nada: le damos los parámetros que fastsimcoal2 ya estimó y le pedimos que genere datos. El script hace cuatro cosas:

1. **Lee su `.bestlhoods`** y divide los tamaños por 2, porque fastsimcoal2 trabaja en copias haploides y msprime en individuos diploides.
2. **Construye la misma historia del modelo BOT1**, en tres etapas, de la más reciente a la más antigua:

| Desde el presente hasta… | Tamaño | Línea del script |
|---|---|---|
| TBOT generaciones atrás | NCUR / 2 | `add_population(initial_size=ncur)` |
| entre TBOT y TEND | NBOT / 2 (el cuello) | `add_population_parameters_change(time=tbot, …)` |
| antes de TEND | NANC / 2 | `add_population_parameters_change(time=tend, …)` |

3. **Simula la genealogía** de 7 individuos (como en Santiago) en una región de 2 Mb, con recombinación de 6 × 10⁻⁹ por sitio por generación (~0,6 cM/Mb, como en el Día 3). Este es el paso clave: fastsimcoal2 asumía sitios independientes (recombinación 0), pero aquí la región está **ligada**. Por eso las simulaciones tienen LD, y RAiSD necesita el LD para calcular μ.
4. **Pone mutaciones** sobre esa genealogía con μ = 2,96 × 10⁻⁹, la misma de fastsimcoal2, y escribe un VCF.

El resultado es una región que tuvo **exactamente la historia demográfica que ustedes estimaron, pero sin ninguna selección**. Todo lo que RAiSD encuentre en ella es producto de la deriva y de la demografía. Pueden ver el script completo con `cat $S/umbral_neutral.py`.

**Paso 2: mirar la simulación.**

```bash
cd ~/Day05_Seleccion/Resultados
grep -v -m 4 "^##" sims_prueba/neutral_001.vcf       # -m 4: grep se detiene a las 4 líneas
grep -vc "^#" sims_prueba/neutral_001.vcf            # número de SNPs
```

El VCF simulado se ve igual que uno real, con algunas diferencias: los individuos se llaman `tsk_0` a `tsk_6`, el cromosoma se llama `sim`, y los genotipos usan `|` en vez de `/`, porque la simulación sabe exactamente qué alelo viene de cada cromosoma (están **en fase**). Tampoco tiene datos faltantes ni errores de genotipado.

**Paso 3: correr RAiSD sobre la simulación.** El mismo comando que usamos con los datos reales:

```bash
cd ~/Day05_Seleccion/Resultados/sims_prueba
RAiSD -n neutral_001 -I neutral_001.vcf -f > /dev/null
sort -k2,2gr RAiSD_Report.neutral_001 | awk '!/^\/\// && n++ < 3'     # los 3 μ más altos
cd ~/Day05_Seleccion/Resultados
```

`awk '!/^\/\// && n++ < 3'` se salta las líneas que empiezan con `//` e imprime solo las tres primeras.

**Paso 4: comparar.** El μ más alto de esta región **neutral**, ¿es mayor o menor que el μ mínimo del top 1% de los datos reales (`echo $TOP1`)? En la prueba del taller, la réplica neutral llegó a μ = 7,5 y el top 1% real empezaba en 12,1.

¿Quiere decir que el top 1% real es selección? Todavía no, por dos razones:
1. **Una réplica es una sola muestra del azar.** Otra región neutral podría llegar más alto. Por eso en la sección 2.3 simulamos 50.
2. **Aunque las 50 réplicas quedaran por debajo de los datos reales**, eso solo diría que los datos son más extremos que **este** modelo neutral. Puede ser selección, o puede ser que el modelo no reproduzca algo de los datos (la densidad de SNPs, cómo se reparte la diversidad, la recombinación). Hay que descartar lo segundo antes de concluir lo primero, y eso es lo que haremos en la sección 2.5.

### 2.3 Muchas réplicas: el umbral neutral

Una réplica es una sola muestra del azar. Para saber qué tan alto puede llegar μ sin selección, necesitamos muchas. Lo que hicimos a mano lo repetimos **50 veces**: simular, correr RAiSD y guardar los μ.

**Paso 1: simular 50 regiones.** Tarda unos 2 minutos; la pantalla va mostrando cada réplica a medida que termina, así que no se asusten si parece lento:

```bash
cd ~/Day05_Seleccion/Resultados
python $S/umbral_neutral.py simular $BEST 50 sims
ls sims | head
```

**Paso 2: RAiSD sobre cada una.** Es el paso 3 de la sección 2.2, dentro de un loop:

```bash
cd ~/Day05_Seleccion/Resultados/sims
for v in neutral_*.vcf; do
  RAiSD -n ${v%.vcf} -I $v -f > /dev/null
  echo "listo: $v"
done
cd ~/Day05_Seleccion/Resultados
```

`${v%.vcf}` es el nombre del archivo sin la terminación `.vcf` (por ejemplo, `neutral_007`).

**Paso 3: calcular el umbral.** El script junta los μ de las 50 réplicas y calcula dos umbrales:

```bash
cd ~/Day05_Seleccion/Resultados
python $S/umbral_neutral.py umbral sims/
cat umbral_neutral.txt
```

- **P99 de μ neutral (por sitio):** el valor que supera el 1% de todas las posiciones neutrales. Es el equivalente al top 1%, pero calibrado con su demografía en vez de con los propios datos.
- **P95 del máximo por réplica (estricto):** de cada región neutral de 2 Mb tomamos su μ más alto; el umbral es el valor que solo el 5% de esas regiones supera.

> **Para escalar:** en un análisis real se simulan 1.000 réplicas o más, y entonces conviene lanzarlas como un *job array* de SLURM, igual que las réplicas de fastsimcoal2 (Día 4, sección 3.4).

⏳ Si algo falla, usen el respaldo: `cp ../Data/respaldo/umbral_neutral.txt .`

### 2.4 Aplicar el umbral a los datos reales

¿Cómo se lee la comparación? Las simulaciones son nuestra **hipótesis nula**: regiones con la historia de Santiago y sin selección.

- Con el **P99**, sin selección esperaríamos que ~1% de las posiciones reales lo superen. Si lo supera mucho más del 1%, los datos tienen más valores extremos de los que explica la demografía. Si lo supera menos del 1%, la simulación produce valores más extremos que los datos.
- Con el **umbral estricto**, la escala es la región de 2 Mb. El cromosoma 9 tiene ~49 regiones de 2 Mb, así que, sin selección, esperaríamos que ~5% de ellas (unas 2 o 3) tengan al menos un valor sobre el umbral.

```bash
cd ~/Day05_Seleccion/Resultados
P99=$(grep P99 umbral_neutral.txt | cut -f2)
ESTR=$(grep P95_max umbral_neutral.txt | cut -f2)
echo "Top 1% empírico:  μ >= $TOP1   -> $N1 posiciones"
echo "P99 neutral:      μ >= $P99    -> $(awk -v t=$P99 '$3 >= t' raisd.tsv | wc -l) de $TOTAL posiciones (esperado: 1%)"

# Ventanas de 2 Mb con al menos un valor sobre el umbral estricto
TOTALV=$(awk '{print int($2/2000000)}' raisd.tsv | sort -u | wc -l)
SOBRE=$(awk -v t=$ESTR '$3 >= t {print int($2/2000000)}' raisd.tsv | sort -u | wc -l)
echo "Estricto (P95):   μ >= $ESTR -> $SOBRE de $TOTALV ventanas de 2 Mb (esperadas sin selección: $(awk -v n=$TOTALV 'BEGIN{printf "%.1f", n*0.05}'))"

Rscript $S/plot_manhattan.R raisd RAiSD_Report.SANTIAGO - $ESTR ../Data/CDS_genes_chr9.bed
```

En el Manhattan, la línea roja punteada es el top 1% empírico y la azul es el umbral estricto.

> [!WARNING]
> **Con varios cromosomas.** Aquí trabajamos con un solo cromosoma, así que basta con ordenar y graficar por posición. Con varios, la posición vuelve a cero en cada cromosoma: si grafican la posición tal cual, todos los cromosomas quedan superpuestos sobre el mismo eje, desde 0 hasta el largo del más grande. El Manhattan clásico usa una **posición acumulada**: a cada cromosoma se le suma el largo de todos los anteriores, y se alternan dos colores para distinguirlos. Lo mismo vale para las ventanas: `int($2/2000000)` juntaría la ventana 0 del cromosoma 1 con la ventana 0 del cromosoma 2, así que la clave tiene que incluir el cromosoma (`$1 ":" int($2/2000000)`).

En la prueba del taller salió algo así:

> [!NOTE]
> ```text
> Top 1% empírico:  μ >= 12,05  -> 5.490 posiciones
> P99 neutral:      μ >= 4,91   -> 46.374 de 549.081 posiciones (esperado: 1%)
> Estricto (P95):   μ >= 11,94  -> 49 de 49 ventanas de 2 Mb (esperadas sin selección: 2,5)
> ```

**Todo el cromosoma supera el umbral.** Un 8% de las posiciones supera el P99 (en vez de 1%), y las 49 regiones de 2 Mb superan el umbral estricto (en vez de 2 o 3). ¿Hay selección en todo el cromosoma? Es muy poco probable. Lo más razonable es que **la simulación no se parece a los datos** en algo importante. Antes de creerle a un umbral, hay que averiguar en qué.

### 2.5 ¿Por qué la simulación no se parece a los datos?

**Primera sospecha: la cantidad de SNPs.** Comparen la densidad de SNPs de los datos y de la simulación:

```bash
cd ~/Day05_Seleccion/Resultados
REAL=$(bcftools view -c 1:minor -H santiago_chr9.vcf.gz 2>/dev/null | wc -l)
echo "Real:     $(( REAL * 2 / 96 )) SNPs por cada 2 Mb (aprox.)"
echo "Simulado: $(grep -vc '^#' sims/neutral_001.vcf) SNPs en 2 Mb"
```

En la prueba del taller, la simulación tenía ~17.000 SNPs por cada 2 Mb y los datos ~15.400: una diferencia de solo 10%. Con una densidad tan parecida, la cantidad de SNPs no puede explicar que **todo** el cromosoma supere el umbral. (Si quieren probarlo, el script permite cambiar la μ de la simulación con un quinto argumento, por ejemplo `simular $BEST 50 sims_cal 2.67e-9`, que iguala la densidad.)

**Segunda sospecha: cómo están repartidos los SNPs.** RAiSD usa ventanas de 50 SNPs, y uno de sus tres componentes (la variación) crece con el **ancho físico** de la ventana. Comparemos el ancho de las ventanas de 50 SNPs en los datos y en la simulación:

```bash
cd ~/Day05_Seleccion/Resultados
ancho () { grep -v "^#" "$@" | cut -f2 | awk '{p[NR]=$1} END {for (i=1; i<=NR-49; i++) print p[i+49]-p[i]}'; }
resumen () { sort -n | awk '{a[NR]=$1} END {printf "mediana %d | p99 %d | máximo %d\n", a[int(NR/2)], a[int(NR*0.99)], a[NR]}'; }

echo -n "Real:     "; ancho santiago_chr9.vcf | resumen
echo -n "Simulado: "; for f in sims/neutral_*.vcf; do ancho $f; done | resumen
```

> [!NOTE]
> ```text
> Real:     mediana 3813 | p99 30834 | máximo 90268
> Simulado: mediana 5592 | p99 8969 | máximo 12595
> ```

Los datos reales son **más densos** en la mayor parte del cromosoma (mediana de 3,8 kb), pero tienen una cola larga de ventanas enormes, de hasta 90 kb: SNPs agrupados y separados por tramos con muy pocos SNPs. En la simulación la densidad es pareja y la ventana más ancha mide 12,6 kb.

**¿Los picos de RAiSD están en esos tramos?** RAiSD puede reportar sus tres componentes por separado con la opción `-R`:

```bash
cd ~/Day05_Seleccion/Resultados
RAiSD -n SANT_R -I santiago_chr9.vcf -R -f > /dev/null
# Columnas: posición, inicio y fin de la ventana, componentes de variación, SFS y LD, y μ
# Los 10 μ más altos: posición, ancho de la ventana, los tres componentes y μ
awk '!/^\/\// {print $1, $3-$2, $4, $5, $6, $7}' RAiSD_Report.SANT_R | sort -k6,6gr | awk 'n++ < 10'
```

En la prueba del taller, las ventanas de los 10 picos más altos medían **entre 22 y 62 kb**: de 6 a 16 veces la ventana típica de los datos (~3,8 kb), y todas más anchas que la ventana más ancha de cualquier simulación (12,6 kb). Los picos de RAiSD están justo en los tramos con pocos SNPs.

**¿Tramo sin datos o tramo sin diversidad?** Un tramo con pocos SNPs puede ser dos cosas muy distintas:
1. **Un hueco técnico:** la región se filtró (repeticiones, mala mapeabilidad, baja cobertura). No hay SNPs porque **no hay datos**.
2. **Diversidad baja real:** la región tiene datos, pero casi todos los sitios son monomórficos. Eso sí es compatible con un barrido.

Tomemos un pico dentro de los primeros 20 Mb, donde tenemos el VCF con **todos los sitios** (también los invariantes). En 9,9 Mb hay una posición que supera el umbral estricto (μ = 13,4) con una ventana de 33 kb, nueve veces la típica. Comparemos esa región con una región de control del mismo tamaño:

```bash
cd ~/Day05_Seleccion/Resultados
REG=NC_046162.1:9866000-9934000          # la región del pico de 9,9 Mb (68 kb)
CTRL=NC_046162.1:12000000-12068000       # una región de control del mismo tamaño

for r in $REG $CTRL; do
  tot=$(bcftools view -H -r $r ../Data/allsites_chr9_20Mb.vcf.gz 2>/dev/null | wc -l)
  echo "$r  sitios con datos: $tot de 68000"
done

# SNPs polimórficos en cada población, en el pico y en el control
for p in santiago brasil argentina madrededios; do
  awk -v p=$p '$2 == p {print $1}' ../Data/popmap.txt > $p.txt
  a=$(bcftools view -r $REG  -S $p.txt -c 1:minor -H ../Data/dataset_taller_chr9.vcf.gz 2>/dev/null | wc -l)
  b=$(bcftools view -r $CTRL -S $p.txt -c 1:minor -H ../Data/dataset_taller_chr9.vcf.gz 2>/dev/null | wc -l)
  echo -e "$p\tpico: $a\tcontrol: $b"
done
```

> [!NOTE]
> ```text
> NC_046162.1:9866000-9934000  sitios con datos: 64433 de 68000
> NC_046162.1:12000000-12068000  sitios con datos: 67220 de 68000
> santiago        pico: 141       control: 440
> brasil          pico: 141       control: 240
> argentina       pico: 136       control: 812
> madrededios     pico: 86        control: 335
> ```

La región **tiene datos** (95% de los sitios), pero tiene **pocos SNPs en todas las poblaciones**, no solo en Santiago. Argentina y Madre de Dios tienen incluso menos diversidad relativa que Santiago. Si fuera un barrido reciente en Santiago, por la invasión, el valle debería ser propio de Santiago.

**Conclusión:** el genoma real tiene regiones con mucha menos diversidad que el promedio, en todas las poblaciones. Puede deberse a baja mutación o recombinación, a selección de fondo (la eliminación constante de mutaciones deletéreas reduce la diversidad de los sitios ligados), o a barridos antiguos, anteriores a la separación de las poblaciones. La simulación neutral reparte la diversidad de forma pareja y no tiene esas regiones, así que el umbral queda demasiado bajo. Para que el umbral funcionara, la simulación tendría que incluir esa heterogeneidad, por ejemplo con un mapa de recombinación real.

> **Un contraejemplo para mirar:** no todos los picos vienen de ventanas anchas. El pico más alto de los primeros 20 Mb, en 0,79 Mb (μ = 63,6), tiene una ventana de 10,7 kb, dentro del rango de las simulaciones. Ese tipo de pico, alto y con una ventana normal, es el que merece una segunda mirada.

> **La lección:** un umbral neutral solo vale si la simulación se parece a los datos, y hay que comprobarlo antes de creerle. "Más extremo que mi simulación neutral" significa "más extremo que **este** modelo neutral".

**Preguntas:**
- ¿Qué fracción de sus posiciones supera el P99 neutral? ¿Cuántas ventanas de 2 Mb superan el umbral estricto? ¿Qué esperarían sin selección?
- Si el umbral neutral hubiera quedado **por encima** del top 1% empírico, ¿qué significaría para los candidatos del top 1%?
- Si hubieran usado μ = 2,5 × 10⁻⁸ (~8 veces más alto, una tasa habitual en mamíferos), fastsimcoal2 habría estimado un Ne ~8 veces menor. ¿Cambiaría la cantidad de SNPs simulados? ¿Y la recombinación respecto de la mutación? (pista: el SFS fija θ = 4·Ne·μ; la recombinación por par de bases es fija.)
- RAiSD en una sola población no distingue un barrido propio de Santiago de una región con baja diversidad en todas las poblaciones. ¿Qué tipo de método haría falta? (Lo veremos en el Taller 3.)

## 3. Anotación funcional (cruce con genes)

Una lista de coordenadas no dice mucho biológicamente. Necesitamos saber si esos sitios candidatos "cayeron" dentro de un gen. Para eso usamos `bedtools intersect`, que superpone nuestra lista de candidatos con el archivo de anotación de genes (`CDS_genes_chr9.bed`), como dos capas de un mapa.

**¿De dónde salió `CDS_genes_chr9.bed`?** Para saber "qué gen es qué" dependemos de que exista un **genoma de referencia anotado**:

1. **En especies con genoma de referencia anotado** (*R. rattus* y *R. norvegicus*, humanos, *Arabidopsis*): se publica un archivo GFF o GFF3 (*General Feature Format*) con las coordenadas de todos los genes, exones y CDS. Nosotros descargamos el GFF de la referencia de *R. rattus* desde NCBI y lo convertimos a BED, quedándonos con las regiones codificantes (CDS) del cromosoma 9.
2. **En especies no modelo**, si solo tienen un genoma a nivel de *scaffolds* y sin anotación oficial:
   - Tendrán que anotar su genoma con herramientas como MAKER, BRAKER o Augustus.
   - O bien mapear sus lecturas contra el genoma anotado de una especie cercana (por ejemplo, usar *Rattus norvegicus* para estudiar roedores silvestres menos estudiados).

**Ojo con lo que acabamos de ver:** como el umbral neutral queda bajo, la lista de candidatos va a incluir muchas regiones de baja diversidad compartida, no solo barridos de Santiago. Tómenla como una lista de regiones **a revisar**, no como genes bajo selección. En el Taller 3 (PBS) y en el Taller 4 (comparación) veremos cuáles se sostienen.

```bash
cd ~/Day05_Seleccion/Resultados
# Candidatos sobre el umbral estricto (si son muy pocos, usen $P99)
awk -v t=$ESTR -v OFS='\t' '$3 >= t {print $1, int($2)-1, int($2), $3}' raisd.tsv > cand_raisd.bed
wc -l cand_raisd.bed

# Cruzar con genes
# -a: nuestro archivo de posiciones candidatas
# -b: el archivo con la ubicación de los genes
# -wb: si hay coincidencia, escribe también la línea del gen
bedtools intersect -a cand_raisd.bed -b ../Data/CDS_genes_chr9.bed -wb > raisd_hits.txt

# Lista limpia de genes únicos: cortamos la columna 8 (nombre del gen), ordenamos y quitamos duplicados
cut -f 8 raisd_hits.txt | sort -u > genes_candidatos_raisd.txt

echo "------------------------------------------------"
echo "Número de genes candidatos detectados por RAiSD:"
wc -l < genes_candidatos_raisd.txt
echo "------------------------------------------------"
echo "Primeros 10 genes candidatos:"
head genes_candidatos_raisd.txt
```

¿Por qué la columna 8? `cand_raisd.bed` tiene 4 columnas y `CDS_genes_chr9.bed` agrega las suyas a continuación: cromosoma (5), inicio (6), fin (7) y **nombre del gen (8)**.

Ojo: aquí cruzamos solo la **posición** donde μ es máximo con los genes. Un barrido afecta una región de decenas de kb alrededor; en un análisis real se toma una ventana alrededor de cada pico.

**Desafío rápido:** copien uno de los nombres de genes que aparecieron y búsquenlo en NCBI Gene (https://www.ncbi.nlm.nih.gov/gene). ¿Tiene alguna función relacionada con el metabolismo, la inmunidad o el comportamiento? Recuerden que estamos viendo ratas de una ciudad.

**¿Qué son los genes `LOC…`?** Es muy probable que en la lista encuentren nombres como `LOC116909089`. Son genes **predichos automáticamente** por el programa de anotación de NCBI (Gnomon), a partir de secuencias similares en otras especies, que todavía no tienen un nombre funcional confirmado (como *Tp53* o *Mc1r*).

¿Qué hacer si les sale uno?
- No se frustren si no aparece nada en Google.
- Busquen el identificador en NCBI Gene. A menudo la descripción dice *"similar to…"* o indica el ortólogo en ratón (*Mus musculus*) o humano. La función de ese ortólogo es su mejor pista sobre qué hace el gen en la rata.
- Desconfíen un poco: si el gen es una predicción, también puede serlo su estructura (recuerden el aviso `WARNING_TRANSCRIPT_NO_START_CODON` del Día 3).

Para resaltar un gen en el Manhattan:

```bash
cd ~/Day05_Seleccion/Resultados
Rscript $S/plot_manhattan.R raisd RAiSD_Report.SANTIAGO NOMBRE_DEL_GEN $ESTR ../Data/CDS_genes_chr9.bed
```

**Referencias:** Alachiotis & Pavlidis 2018 (*Commun Biol*, RAiSD); Baumdicker et al. 2022 (*Genetics*, msprime); Jensen et al. 2005 (*Genetics*); Yu et al. 2022 (*Nat Commun*).
