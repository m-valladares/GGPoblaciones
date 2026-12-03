# Taller 1: Barridos selectivos con RAiSD y umbral neutral por simulación

**Día 5 (mañana) · Modelo de estudio:** *Rattus rattus*, Santiago, cromosoma 9

**Objetivos:**
1. Detectar barridos selectivos con RAiSD.
2. Ver por qué el **top 1% empírico** no basta en una población fundadora.
3. Calcular un **umbral neutral** simulando datos con la demografía que ustedes estimaron ayer con fastsimcoal2.

> **Cómo leer este práctico**
> - Los bloques que dicen `bash` son **comandos**: se copian y se pegan en la terminal.
> - Los bloques que dicen `text` son **salidas de ejemplo**: **no se copian**, son para comparar con lo que les salga.
> - Cada bloque que genera archivos parte con `cd ~/Day05_Seleccion/Resultados`. La carpeta `Data/` es del instructor y es de **solo lectura**.

 ---

Trabajarán con datos de *Rattus rattus* (rata negra), una de las especies invasoras más exitosas del mundo. Su genoma completo es enorme (~2,8 Gb). Para que el práctico sea viable en tiempo real, nos centraremos en el **cromosoma 9** de la población de Santiago, donde buscaremos "huellas" de adaptación reciente.

## 0. Inicio de sesión y ambiente

Antes de empezar hay que salir del nodo de acceso (login) y pedir un nodo de cómputo, para no saturar el servidor que comparten todos los usuarios del NLHPC:

```bash
srun -p mi100 --reservation=mi100_genom --gres=gpu:1 --pty --mem=4G -n 1 -c 1 --time=03:00:00 /bin/bash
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

### 0.1 ¿Tienen su mejor modelo de ayer?

El umbral neutral se calcula con **la demografía que estimaron ustedes**: la mejor réplica del modelo BOT1 de Santiago. Revisen que exista:

```bash
ls ~/Day04_fsc/fsc_taller/Santiago_BOT1/Santiago_BOT1.bestlhoods
```

Si no existe, es porque todavía no corrieron el resumen de las réplicas (Día 4, sección 4.3). Córranlo ahora:

```bash
cd ~/Day04_fsc/fsc_taller
python $S/resumen_fsc.py Santiago CONST BOT1
cd ~/Day05_Seleccion/Resultados
```

Si sus réplicas no terminaron, usen el respaldo:

```bash
mkdir -p ~/Day04_fsc/fsc_taller/Santiago_BOT1
cp ../Data/respaldo/Santiago_BOT1.bestlhoods ~/Day04_fsc/fsc_taller/Santiago_BOT1/
```

Guardemos la ruta en una variable para no escribirla cada vez:

```bash
BEST=~/Day04_fsc/fsc_taller/Santiago_BOT1/Santiago_BOT1.bestlhoods
cat $BEST
```

## 1. RAiSD sobre los datos reales

**¿Qué hace este programa?** A diferencia de otros métodos que buscan una sola señal, RAiSD calcula un estadístico compuesto (μ) que busca la "tormenta perfecta" de un barrido selectivo (*selective sweep*):

1. **Reducción de variabilidad (valle de diversidad):** como todos descienden del mismo cromosoma "ganador", la diversidad baja drásticamente cerca del sitio seleccionado. *¿Todos los individuos se parecen mucho en esta zona?*
2. **Desviación del SFS:** a los costados aparecen muchas mutaciones nuevas y raras mientras la región se recupera del barrido, además de variantes de alta frecuencia que viajaron junto al alelo ganador. *¿Hay un exceso de variantes raras (muchos singletons)?*
3. **Desequilibrio de ligamiento (LD):** se forman bloques largos de variantes que se heredan juntas más de lo esperado, a cada lado del sitio seleccionado, pero no **entre** los dos lados (la recombinación los separó). *¿Hay bloques de variantes que siempre aparecen juntas?*

RAiSD recorre el cromosoma con una ventana de 50 SNPs y calcula μ en cada posición. Mientras más alto μ, más se parece la región a un barrido.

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

```text
// NC_046162.1
52290   6.453e+00
52726   6.401e+00
```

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

### 2.1 Una réplica a mano

Antes de simular 50 regiones, hagamos **una** y miremos qué pasa en cada paso.

**Paso 1: simular una región neutral.** El script lee sus parámetros de BOT1 y simula con msprime una región de 2 Mb, con 7 individuos (como en Santiago), sin selección:

```bash
cd ~/Day05_Seleccion/Resultados
python $S/umbral_neutral.py simular $BEST 1 sims_prueba
```

```text
Modelo BOT1 (diploides): NCUR=190,000  NBOT=1,000  NANC=200,000  TBOT=300 gen  TEND=320 gen
  réplica 1/1: 14,028 SNPs
```

(Sus números serán otros: son sus parámetros.) Fíjense en que el script **divide los tamaños por 2**: fastsimcoal2 los reporta en copias haploides y msprime los usa en individuos diploides. Los supuestos fijos son:

- μ = 2,96 × 10⁻⁹ por sitio por generación, el mismo de fastsimcoal2.
- Recombinación = 6 × 10⁻⁹ por sitio por generación (~0,6 cM/Mb, como en el Día 3).

Abran el script con `cat $S/umbral_neutral.py`: la función `simular` son unas 20 líneas.

**Paso 2: mirar la simulación.** Es un VCF común y corriente:

```bash
cd ~/Day05_Seleccion/Resultados
grep -v "^##" sims_prueba/neutral_001.vcf | head -4
grep -vc "^#" sims_prueba/neutral_001.vcf          # número de SNPs
```

¿Cuántos SNPs tiene esta región de 2 Mb? ¿Cuántos tiene en promedio una región de 2 Mb en los datos reales? (pista: `grep -vc "^#" santiago_chr9.vcf`, y el cromosoma mide ~96,7 Mb). Si la simulación tiene muchos más o muchos menos SNPs que los datos, el modelo no está reproduciendo bien la diversidad.

**Paso 3: correr RAiSD sobre la simulación.** El mismo comando que usamos con los datos reales:

```bash
cd ~/Day05_Seleccion/Resultados/sims_prueba
RAiSD -n neutral_001 -I neutral_001.vcf -f > /dev/null
sort -k2,2gr RAiSD_Report.neutral_001 | grep -v "^//" | head -3     # los 3 μ más altos
cd ~/Day05_Seleccion/Resultados
```

**Paso 4: comparar.** El μ más alto de esta región **neutral**, ¿es mayor o menor que el μ mínimo del top 1% de los datos reales (`echo $TOP1`)?

Si una sola región neutral de 2 Mb ya tiene valores dentro del "top 1%" real, el top 1% está lleno de posiciones que la demografía sola puede producir.

### 2.2 Muchas réplicas: el umbral neutral

Una réplica es una sola muestra del azar. Para saber qué tan alto puede llegar μ sin selección, necesitamos muchas. Lo que hicimos a mano lo repetimos **50 veces**: simular, correr RAiSD y guardar los μ.

**Paso 1: simular 50 regiones** (unos 2 minutos):

```bash
cd ~/Day05_Seleccion/Resultados
python $S/umbral_neutral.py simular $BEST 50 sims
ls sims | head
```

**Paso 2: RAiSD sobre cada una.** Es el paso 3 de la sección 2.1, dentro de un loop:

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
- **P95 del máximo por réplica (estricto):** de cada región neutral de 2 Mb tomamos su μ más alto; el umbral es el valor que solo el 5% de esas regiones supera. Si una región real lo supera, es más extrema que el 95% de las regiones neutrales.

> **Para escalar:** en un análisis real se simulan 1.000 réplicas o más, y entonces conviene lanzarlas como un *job array* de SLURM, igual que las réplicas de fastsimcoal2 (Día 4, sección 3.4).

⏳ Si algo falla, usen el respaldo: `cp ../Data/respaldo/umbral_neutral.txt .`

> **Supuestos explícitos:** la tasa de recombinación es una aproximación para rata, las simulaciones no tienen errores de genotipado (los datos sí), y el modelo BOT1 es una simplificación de la historia de Santiago (¿se acuerdan del exceso de singletons que no ajustaba?). Por eso el umbral es aproximado.

### 2.3 Comparar los tres umbrales

```bash
cd ~/Day05_Seleccion/Resultados
P99=$(grep P99 umbral_neutral.txt | cut -f2)
ESTR=$(grep P95_max umbral_neutral.txt | cut -f2)
echo "Top 1% empírico:  μ >= $TOP1   -> $N1 posiciones"
echo "P99 neutral:      μ >= $P99    -> $(awk -v t=$P99 '$3 >= t' raisd.tsv | wc -l) posiciones"
echo "Estricto (P95):   μ >= $ESTR   -> $(awk -v t=$ESTR '$3 >= t' raisd.tsv | wc -l) posiciones"

Rscript $S/plot_manhattan.R raisd RAiSD_Report.SANTIAGO - $ESTR ../Data/CDS_genes_chr9.bed
ls *.png
```

En el Manhattan, la línea roja punteada es el top 1% empírico y la azul es el umbral estricto.

**Preguntas:**
- ¿El umbral neutral queda por encima o por debajo del top 1%? ¿Qué significa cada caso?
- ¿Cuántas regiones sobreviven al umbral estricto? Esas son sus candidatas más robustas.
- Si hubieran usado el μ del año pasado (2,5 × 10⁻⁸, ~8 veces más alto), las simulaciones tendrían otra cantidad de SNPs. ¿Cambiaría el umbral?

## 3. Anotación funcional (cruce con genes)

Una lista de coordenadas no dice mucho biológicamente. Necesitamos saber si esos sitios candidatos "cayeron" dentro de un gen. Para eso usamos `bedtools intersect`, que superpone nuestra lista de candidatos con el archivo de anotación de genes (`CDS_genes_chr9.bed`), como dos capas de un mapa.

**¿De dónde salió `CDS_genes_chr9.bed`?** Para saber "qué gen es qué" dependemos de que exista un **genoma de referencia anotado**:

1. **En especies con buena anotación** (*Rattus*, humanos, *Arabidopsis*): se publica un archivo GFF o GFF3 (*General Feature Format*) con las coordenadas de todos los genes, exones y CDS. Nosotros descargamos el GFF de la referencia de *R. rattus* desde NCBI y lo convertimos a BED, quedándonos con las regiones codificantes (CDS) del cromosoma 9.
2. **En especies no modelo**, si solo tienen un genoma a nivel de *scaffolds* y sin anotación oficial:
   - Tendrán que anotar su genoma con herramientas como MAKER, BRAKER o Augustus.
   - O bien mapear sus lecturas contra el genoma anotado de una especie cercana (por ejemplo, usar *Rattus norvegicus* para estudiar roedores silvestres menos estudiados).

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
