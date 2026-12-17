# 04. Estructura genética

En esta guía usaremos dos archivos:

- `Orestias_maf.recode.vcf` (sin LD pruning) para F<sub>ST</sub>.
- `Orestias_FINAL_PCA.vcf` (con LD pruning) para PCA y ADMIXTURE.

## Hipótesis (antes de calcular)

Las cuatro especies viven en el Altiplano: Ascotán y Carcote en salares, y Lauca y Chungará en el Parque Nacional Lauca. Compararemos dos pares de especies con historias de divergencia distintas:

- **Divergencia antigua: Ascotán vs. Carcote (salares).** Sistemas aislados entre sí, posiblemente desde hace mucho tiempo.
- **Divergencia reciente: Lauca vs. Chungará (Parque Nacional Lauca).** El Lago Chungará se formó cuando el colapso del volcán Parinacota represó el antiguo drenaje; antes de eso, ambos sistemas podrían haber estado conectados.

> **Para pensar (escribe tu predicción):** ¿qué par de especies esperas que tenga mayor F<sub>ST</sub>? ¿Cuántos grupos genéticos esperas ver en el PCA y en ADMIXTURE? ______

---

## 0. Lanzar todo el análisis con `sbatch` (hazlo primero)

En esta guía no correremos los comandos uno por uno en una sesión `srun`. Mandaremos **un solo trabajo** a la cola del clúster con `sbatch`, que corre todo de una vez: F<sub>ST</sub>, PCA, ADMIXTURE y los gráficos de R. Mientras corre (unos minutos), revisaremos juntos qué hace cada paso. Al terminar, solo hay que descargar los resultados.

> **¿`srun` o `sbatch`?** Con `srun` pides un nodo y trabajas en él "en vivo": si se corta internet o cierras VS Code, el trabajo se pierde. Con `sbatch` le entregas al clúster un *script* con todas las instrucciones; el trabajo espera su turno en la cola, corre solo aunque cierres la sesión y deja todo lo que imprime en un archivo `.out`. Es la forma normal de correr análisis largos en una tesis.

**1. Copia el script y mándalo a la cola.** Esto se corre en el nodo de acceso (no necesitas `srun`):

```bash
cd ~/Day03/Resultados_Estudiante
cp /home/courses/student29/Day03/scripts_R/04_estructura.sbatch .
sbatch 04_estructura.sbatch
```

El clúster responde `Submitted batch job 123456`. Ese número es el identificador de tu trabajo.

**2. Revisa el estado del trabajo:**

```bash
sacct -j 123456 --format=JobID,JobName,State,Elapsed     # cambia 123456 por tu número
tail -f estructura_123456.out                            # Ctrl+C para dejar de mirar
```

`State` pasa de `PENDING` (en la cola) a `RUNNING` y luego a `COMPLETED`. Si dice `FAILED`, mira el final del `.out`: ahí está el mensaje de error.

**3. ¿Qué hace el script?** Ábrelo en VS Code (`04_estructura.sbatch`). Tiene las mismas partes que las secciones 1 a 3 de esta guía:

| Parte del script | Qué hace | Sección de esta guía |
|---|---|---|
| Líneas `#SBATCH` | Piden los recursos: partición, 2 CPUs, 4 GB de memoria, máximo 1 hora, y el nombre del archivo `.out` | — |
| `set -euo pipefail` | Detiene el script en el primer error, en vez de seguir con archivos incompletos | — |
| 0. Revisar las entradas | Si te falta algún archivo de la guía 02 o 03, usa la copia del equipo docente y lo avisa en el `.out` | — |
| Programas | Activa `filt_vcf` (VCFtools) y carga los módulos de PLINK 2 y ADMIXTURE | `00_configuracion_cluster.md` |
| 1. F<sub>ST</sub> | VCFtools con `--weir-fst-pop` para los dos pares de especies | 1 |
| 2. PCA | PLINK 2 con `--pca 59` | 2 |
| 3. ADMIXTURE | Formato binario de PLINK, truco de los scaffolds y K = 2 a 5 con 3 semillas | 3.1 a 3.3 |
| 4. Gráficos en R | Arma la carpeta `descarga_04/`, activa el ambiente `r_taller` (R + tidyverse) y corre `04b`, `04c` y `04d` adentro. El ambiente está instalado en la cuenta del equipo docente y se activa por su ruta completa (`conda activate /home/courses/student29/.conda/envs/r_taller`), así que no tienes que instalar nada | Descargar los resultados |
| 5. Resumen | Escribe en el `.out` el F<sub>ST</sub> global, el % de varianza de los PCs y el CV error | Tablas "Anota tus resultados" |

> **Desde aquí, no corras los bloques de código de las secciones 1 a 3:** ya los corrió el trabajo. Léelos para entender cada paso. Los números para completar las tablas están al final de tu `estructura_<número>.out`. Los comandos `grep` y `awk` que solo leen resultados sí puedes correrlos.

<details>
<summary><b>Si tu trabajo falló o no alcanzaste a mandarlo</b></summary>

Copia los resultados que dejó listos el equipo docente y sigue con la descarga:

```bash
cp -r /home/courses/student29/Day03/Resultados_Estudiante/descarga_04 ~/Day03/Resultados_Estudiante/
```

</details>

---

## 1. F<sub>ST</sub> entre pares de especies

El F<sub>ST</sub> mide qué proporción de la variación genética total se debe a diferencias entre grupos (aquí, entre las dos especies de cada par). Un valor de 0 indica que se comportan como una sola población panmíctica; un valor de 1 indica que están fijadas para alelos distintos.

```bash
# Divergencia antigua (salares): Ascotán vs. Carcote
vcftools --vcf Orestias_maf.recode.vcf \
  --weir-fst-pop Ascotan.txt \
  --weir-fst-pop Carcote.txt \
  --out FST_Antigua_Ascotan_Carcote 2>&1 | tee FST_Antigua_Ascotan_Carcote.log

# Divergencia reciente (Parque Nacional Lauca): Lauca vs. Chungará
vcftools --vcf Orestias_maf.recode.vcf \
  --weir-fst-pop Lauca.txt \
  --weir-fst-pop Chungara.txt \
  --out FST_Reciente_Lauca_Chungara 2>&1 | tee FST_Reciente_Lauca_Chungara.log

# EXPLICACIÓN DE LOS PARÁMETROS:
# --weir-fst-pop: archivo .txt con la lista de individuos de cada especie (uno por especie).
# --out: genera PREFIJO.weir.fst, con el FST de cada sitio.
# 2>&1 | tee PREFIJO.log: muestra en pantalla lo que informa vcftools (incluido el FST global)
#                         y además lo guarda en el archivo PREFIJO.log.
```

> **¿Por qué el `| tee`?** Las versiones recientes de VCFtools ya no crean un archivo `.log`: solo muestran el resumen en pantalla. El F<sub>ST</sub> global sale en ese resumen, así que lo guardamos en un archivo para poder leerlo después desde R. `2>&1` junta los dos canales de salida de un programa (la salida normal y los mensajes) y `tee` los muestra en pantalla y a la vez los escribe en un archivo.

El F<sub>ST</sub> global aparece al final del archivo `.log`:

```bash
grep "Fst estimate" FST_Antigua_Ascotan_Carcote.log FST_Reciente_Lauca_Chungara.log
```

**Anota tus resultados:**

| Comparación | Mean F<sub>ST</sub> | Weighted F<sub>ST</sub> |
|-------------|------|------|
| Divergencia antigua: Ascotán vs. Carcote | | |
| Divergencia reciente: Lauca vs. Chungará | | |

### ¿Qué valor mirar? (Mean vs. Weighted)

El estimador de Weir y Cockerham (1984) calcula, en cada sitio, un F<sub>ST</sub> como un cociente: la varianza de las frecuencias alélicas **entre** las dos especies (*a*) dividida por la varianza **total** del sitio (*a* + *b* + *c*, donde *b* y *c* son la varianza entre individuos y dentro de individuos de cada especie). VCFtools entrega dos resúmenes de esos valores:

- El **mean F<sub>ST</sub>** es el **promedio simple** de los F<sub>ST</sub> de cada sitio: todos los sitios pesan lo mismo.
- El **weighted F<sub>ST</sub>** **no** es un promedio de los F<sub>ST</sub> de cada sitio: suma por separado los numeradores y los denominadores de todos los sitios y luego divide, Σ*a* / Σ(*a* + *b* + *c*). Es el mismo principio que usamos con π en pixy. **Es el valor que se reporta habitualmente**, y el que llamamos "F<sub>ST</sub> global" en esta guía.

**¿Por qué los sitios poco variables dan estimaciones ruidosas?** En un sitio donde el alelo raro aparece en muy pocas copias (por ejemplo, 2 de las 60 copias del par), la varianza total es muy pequeña, así que el F<sub>ST</sub> de ese sitio es un cociente entre dos números muy pequeños. Basta que una sola copia del alelo raro caiga en una especie o en la otra para que el F<sub>ST</sub> del sitio salte de un valor negativo a 0,5 o más. Con solo 15 peces por especie, en estos sitios el azar del muestreo pesa más que la diferenciación real. En el mean F<sub>ST</sub> esos valores erráticos pesan lo mismo que los de un sitio con frecuencias intermedias, que está estimado con mucha más precisión. En el weighted F<sub>ST</sub>, en cambio, cada sitio aporta en proporción a su varianza: los sitios poco variables aportan poco al numerador y al denominador, y casi no mueven el resultado.

> **Recuerda:** el F<sub>ST</sub> global que reportamos (weighted) no es el promedio de los F<sub>ST</sub> por sitio. El promedio simple es el mean F<sub>ST</sub>. Compara los dos valores en tu tabla.

> **Para pensar:** ¿cuántas veces mayor es el F<sub>ST</sub> del par antiguo que el del par reciente? ¿Es coherente con el tiempo que lleva aislado cada par?

<details>
<summary><b>Respuesta</b></summary>

- En la prueba del taller, con el weighted, el F<sub>ST</sub> del par antiguo fue **unas 3 veces** el del par reciente. En los dos pares, el mean salió más bajo que el weighted.
- **Es coherente en la dirección:** el par que lleva más tiempo aislado está más diferenciado. Pero esa razón **no** dice que el par antiguo se separó 3 veces antes, por dos motivos:
  1. F<sub>ST</sub> no crece en línea recta con el tiempo: tiene un techo en 1 y se va "saturando". A medida que más sitios se fijan para alelos distintos, cada generación adicional de aislamiento suma cada vez menos.
  2. F<sub>ST</sub> es relativo: depende de la diversidad **dentro** de cada especie. Carcote tiene la diversidad más baja de las cuatro (guía 03), y eso por sí solo sube el F<sub>ST</sub> del par antiguo.
- Por eso, para comparar tiempos de separación conviene una medida absoluta, como d<sub>XY</sub> (sección 1b).

</details>

## 1b. Divergencia absoluta (d<sub>XY</sub>) entre pares de especies

### ¿Por qué no basta con F<sub>ST</sub>?

F<sub>ST</sub> es una medida **relativa**: compara la diversidad *entre* especies con la diversidad *total*. Por eso depende de cuánta diversidad hay **dentro** de cada especie. Si una especie pasó por un cuello de botella y perdió diversidad, su F<sub>ST</sub> con otra especie sube, aunque se hayan separado hace poco.

d<sub>XY</sub> es una medida **absoluta**: el número promedio de diferencias por sitio entre una secuencia de la especie X y una de la especie Y. No depende de la diversidad interna, así que refleja mejor **el tiempo desde que las especies se separaron**. Las diferencias se acumulan con el tiempo, más la diversidad que ya había en la población ancestral.

| | F<sub>ST</sub> | d<sub>XY</sub> |
|---|---|---|
| Tipo de medida | Relativa (proporción, de 0 a 1) | Absoluta (diferencias por sitio) |
| Depende de la diversidad dentro de cada especie | Sí | No |
| Sube con el tiempo de divergencia | Sí, pero también con cuellos de botella | Sí |
| Necesita sitios invariantes | No | **Sí**, igual que π |

Para la pregunta de esta guía (divergencia antigua vs. reciente) se espera que el par antiguo (Ascotán–Carcote) tenga **mayor d<sub>XY</sub>**. Si tuviera un F<sub>ST</sub> mucho mayor pero un d<sub>XY</sub> parecido al del par reciente, la diferencia en F<sub>ST</sub> vendría más de una baja diversidad en los salares que de un tiempo de separación mayor.

**¿De qué está hecho d<sub>XY</sub>?** Cuando dos especies se separan, sus secuencias ya diferían, porque la población ancestral tenía diversidad. Después, cada linaje acumula mutaciones propias. Así:

**d<sub>XY</sub> = diversidad que ya había en la población ancestral + diferencias acumuladas desde la separación**

Por eso un par de especies recién separadas ya tiene un d<sub>XY</sub> parecido a la diversidad de su ancestro, y d<sub>XY</sub> no crece en proporción directa al tiempo de separación. Para convertirlo en años harían falta la tasa de mutación y el tiempo generacional, que en *Orestias* no se conocen con precisión: en el taller lo usamos solo para **comparar** los dos pares.

> **Para pensar (escribe tu predicción):** ¿qué par de especies tendrá mayor d<sub>XY</sub>? ¿Esperas que la razón entre los d<sub>XY</sub> de ambos pares sea igual a la razón entre sus F<sub>ST</sub>? ______

### Calcular d<sub>XY</sub> con pixy

En la guía 03 ya copiaste el resultado de pixy para d<sub>XY</sub> (`pixy_resultados/orestias_dxy.txt`): el equipo docente lo calculó junto con π, con `--stats pi dxy`, sobre el mismo VCF con todos los sitios y el mismo archivo de poblaciones. Revisa que esté:

```bash
ls -lh pixy_resultados/orestias_dxy.txt
head -3 pixy_resultados/orestias_dxy.txt
```

pixy calcula d<sub>XY</sub> para **todos** los pares de especies del archivo de poblaciones. En R nos quedaremos solo con los dos pares que nos interesan (Ascotán–Carcote y Lauca–Chungará).

El resultado es `pixy_resultados/orestias_dxy.txt`. Tiene las mismas columnas que el archivo de π, pero con dos especies (`pop1`, `pop2`) en vez de una, y `avg_dxy` en vez de `avg_pi`. Igual que con π, el d<sub>XY</sub> de cada par se calcula **sumando** numeradores y denominadores de todas las ventanas:

$$d_{XY} = \frac{\sum \text{diferencias}}{\sum \text{comparaciones}}$$

donde *diferencias* es la columna `count_diffs` y *comparaciones*, la columna `count_comparisons` del archivo de pixy.

Para mirar rápido los valores de tus dos pares en la terminal:

```bash
awk -F'\t' 'NR>1 && (($1=="Ascotan" && $2=="Carcote") || ($1=="Carcote" && $2=="Ascotan") ||
            ($1=="Lauca" && $2=="Chungara") || ($1=="Chungara" && $2=="Lauca")) {
              k = ($1 < $2) ? $1"-"$2 : $2"-"$1; d[k]+=$8; c[k]+=$9 }
            END { for (k in d) printf "%s\tdXY = %.5f\n", k, d[k]/c[k] }' pixy_resultados/orestias_dxy.txt
```

**Anota tus resultados:**

| Par de especies | F<sub>ST</sub> ponderado | d<sub>XY</sub> |
|---|---|---|
| Divergencia antigua: Ascotán vs. Carcote | | |
| Divergencia reciente: Lauca vs. Chungará | | |

<details>
<summary><b>Respuesta (predicción sobre d<sub>XY</sub>)</b></summary>

- El par antiguo tiene mayor d<sub>XY</sub>, igual que mayor F<sub>ST</sub>: las dos medidas ordenan igual.
- Pero las razones **no** son iguales: en la prueba del taller, el par antiguo fue unas 3 veces más diferenciado según F<sub>ST</sub>, pero solo unas 2 veces más divergente según d<sub>XY</sub>.
- ¿Por qué? d<sub>XY</sub> incluye la diversidad que ya tenía el ancestro, que es parecida en los dos pares. Esa "base" común achica la razón. F<sub>ST</sub>, en cambio, sube cuando la diversidad interna baja, como en Carcote.

</details>

---

## 2. PCA en el clúster

Usamos el VCF con LD pruning para evitar que regiones altamente ligadas sesguen los componentes principales.

```bash
ml intel/2022.00
ml PLINK/2.00-linux-avx2

plink2 --vcf Orestias_FINAL_PCA.vcf \
  --double-id --allow-extra-chr \
  --pca 59 \
  --out orestias_pca_results

# --double-id: usa el nombre de la muestra como ID de familia y de individuo.
# --allow-extra-chr: permite procesar scaffolds (necesario en organismos no modelo).
# --pca 59: calcula todos los componentes principales posibles (con 60 peces hay
#           como máximo 59), para obtener el % real de la varianza de cada PC.
```

Al terminar, verás dos archivos clave:

- `orestias_pca_results.eigenvec`: la tabla de coordenadas de cada individuo en cada PC.
- `orestias_pca_results.eigenval`: los autovalores de los 59 PCs calculados.

> **Ojo con el % de varianza.** El autovalor de cada PC mide cuánta de la varianza genética total recoge ese eje, y la varianza total es la **suma de todos los autovalores**. Con 60 peces hay como máximo 59 PCs. Si solo pidieras los primeros 10 (`--pca 10`, lo más común en los tutoriales), PLINK entregaría solo 10 autovalores, y al dividir cada uno por la suma de esos 10 obtendrías el porcentaje **entre los 10 primeros PCs**, que es mayor que el porcentaje real, porque deja fuera la varianza de los otros 49 PCs. Por eso pedimos los 59: con tan pocos individuos tarda lo mismo, y el script de R calcula el % de la varianza total.
>
> En estudios con miles de individuos no se pueden calcular todos los PCs. Ahí se reporta el % entre los PCs calculados (aclarándolo) o se calcula la varianza total por otra vía.

---

## 3. ADMIXTURE

### ¿Cómo funciona ADMIXTURE?

**El modelo.** ADMIXTURE supone que cada individuo desciende, en distintas proporciones, de *K* poblaciones ancestrales, y que cada una de ellas tiene sus propias frecuencias alélicas. Busca dos matrices que expliquen juntas la matriz de genotipos observados (**G**, individuos × SNPs):

- **Q** (individuos × *K*): la **ancestría** de cada individuo, es decir, qué proporción de su genoma viene de cada componente. Es lo que se grafica en los barplots.
- **P** (*K* × SNPs): la **frecuencia alélica** de cada SNP en cada componente ancestral.

Para el individuo *i* y el SNP *j*, la frecuencia esperada del alelo es f<sub>ij</sub> = Σ<sub>k</sub> q<sub>ik</sub> p<sub>kj</sub>, y su genotipo (0, 1 o 2 copias del alelo) sigue una distribución binomial(2, f<sub>ij</sub>). Es el mismo modelo que usa STRUCTURE.

**Tipo de análisis: máxima verosimilitud.** ADMIXTURE busca los valores de Q y P que hacen **más probables los genotipos observados** (la mayor log-verosimilitud), con un algoritmo de optimización rápido. STRUCTURE, en cambio, es bayesiano y recorre las soluciones con MCMC; por eso ADMIXTURE es mucho más rápido con miles de SNPs (Alexander et al. 2009).

**K no se estima: lo fija el usuario.** Por eso se corre el análisis para varios valores de *K* (aquí, de 2 a 5) y después se comparan.

**¿Qué es una semilla?** El algoritmo parte de valores **al azar** de Q y P, y desde ahí va mejorando la solución hasta que ya no puede subir más la verosimilitud. La semilla (opción `-s`) fija ese punto de partida al azar, para que la corrida se pueda repetir. El problema es que la superficie de verosimilitud puede tener varios "picos": según dónde parta, una corrida puede quedar atrapada en un **óptimo local** (un pico más bajo que el mejor). Por eso cada *K* se corre con varias semillas y, para cada *K*, se usa la corrida de **mayor log-verosimilitud**.

**¿Cómo se elige K? El CV error.** Con `--cv`, ADMIXTURE hace una **validación cruzada** (*cross-validation*): divide los genotipos en 5 grupos, oculta uno, ajusta el modelo con el resto, predice los genotipos ocultos y mide cuánto se equivoca; repite con cada grupo y promedia. Ese promedio es el **CV error**. Se elige el *K* con menor error, junto con el PCA, F<sub>ST</sub> y la biología de las especies. No se elige por verosimilitud, porque un *K* mayor casi siempre la aumenta aunque esté sobreajustando (Alexander y Lange 2011).

> **Referencias.** Alexander, D. H., Novembre, J. y Lange, K. (2009). Fast model-based estimation of ancestry in unrelated individuals. *Genome Research*, 19, 1655–1664. https://doi.org/10.1101/gr.094052.109 · Alexander, D. H. y Lange, K. (2011). Enhancements to the ADMIXTURE algorithm for individual ancestry estimation. *BMC Bioinformatics*, 12, 246. https://doi.org/10.1186/1471-2105-12-246

### 3.1. Convertir el VCF a formato binario de PLINK

ADMIXTURE lee archivos binarios de PLINK (`.bed`, `.bim`, `.fam`):

```bash
# Si abriste una sesión nueva desde el PCA, vuelve a cargar PLINK 2
# (los módulos se pierden al cerrar la sesión)
ml intel/2022.00
ml PLINK/2.00-linux-avx2

plink2 --vcf Orestias_FINAL_PCA.vcf \
  --double-id --allow-extra-chr \
  --max-alleles 2 \
  --make-bed \
  --out orestias_admix
```

- `--vcf Orestias_FINAL_PCA.vcf`: el VCF que ya pasó por los filtros de calidad y el LD pruning.
- `--max-alleles 2`: filtro de seguridad; ADMIXTURE solo entiende variantes de dos alelos (ya los filtramos en el paso 0, pero no está de más).
- `--make-bed`: crea tres archivos inseparables:
    - `.bed`: los genotipos comprimidos (no legibles por humanos).
    - `.bim`: información de los SNPs (scaffold, posición y alelos).
    - `.fam`: información de los individuos.
- `--out orestias_admix`: prefijo de los archivos de salida.
- `--allow-extra-chr`: PLINK por defecto espera cromosomas humanos (1–22, X, Y). Como el genoma de referencia está en scaffolds con nombres como `Scaffold_123`, este parámetro le dice que acepte otros nombres.

### 3.2. Truco para los nombres de los scaffolds

ADMIXTURE es muy rígido con los nombres de los cromosomas: solo acepta números enteros. Al ver nombres como `Scaffold_1`, se detiene con el mensaje `Invalid chromosome code! Use integers`.

La solución es reemplazar temporalmente la primera columna del `.bim` (el nombre del scaffold) por un `0`:

```bash
# 1. Copia de seguridad del archivo original
cp orestias_admix.bim orestias_admix.bim.bak

# 2. Cambiar los nombres de los scaffolds por '0' en el archivo .bim
awk 'BEGIN{OFS="\t"} {$1=0; print}' orestias_admix.bim.bak > orestias_admix.bim
```

ADMIXTURE no usa la posición física de los SNPs para estimar ancestría, y como ya hicimos el LD pruning, esto no afecta el resultado.

### 3.3. Ejecutar ADMIXTURE para K = 2 a 5, con 3 semillas

ADMIXTURE parte de valores iniciales aleatorios y puede quedar atrapado en un óptimo local. Por eso **lo corremos varias veces con semillas distintas** (`-s`) y comparamos: si las tres réplicas dan el mismo CV error y la misma log-verosimilitud, el resultado es estable.

Cada semilla se corre en su propia carpeta, porque ADMIXTURE escribe los resultados en el directorio actual y si no los separamos se sobrescriben.

```bash
ml ADMIXTURE/1.3.0-x86_64

for SEED in 1 2 3; do
  mkdir -p admix_seed${SEED}
  cd admix_seed${SEED}
  for K in 2 3 4 5; do
    admixture -s ${SEED} --cv ../orestias_admix.bed ${K} -j2 | tee log_K${K}.out
  done
  cd ..
done
```

- `for SEED in 1 2 3` y `for K in 2 3 4 5`: dos ciclos anidados. Para cada semilla corre ADMIXTURE con K = 2, 3, 4 y 5: 12 corridas en total.
- `mkdir -p admix_seed${SEED}` y `cd admix_seed${SEED}`: crea una carpeta para cada semilla y entra en ella; `cd ..` vuelve a la carpeta anterior al terminar.
- `-s ${SEED}`: la **semilla** del generador de números aleatorios, que define los valores iniciales de la búsqueda. Con la misma semilla, el resultado se puede repetir exactamente.
- `--cv`: activa la **validación cruzada**. Por defecto es de 5 grupos: oculta un quinto de los genotipos, los predice con el resto y repite cinco veces. El resultado es el *CV error* que usamos para elegir K (`--cv=10` usaría 10 grupos).
- `../orestias_admix.bed`: el archivo de genotipos de la sección 3.1 (`..` porque estamos dentro de la carpeta de la semilla). ADMIXTURE busca solo el `.bim` y el `.fam` con el mismo prefijo.
- `${K}`: el número de poblaciones ancestrales que se le pide al modelo. Va siempre después del archivo de entrada.
- `-j2`: usa 2 núcleos (los que pedimos con `srun`).
- `| tee log_K${K}.out`: muestra el avance en pantalla y lo guarda en un archivo, para leer después el CV error y la log-verosimilitud.

Cada corrida deja dos archivos de resultados: `orestias_admix.K.Q`, con la proporción de ancestría de cada pez en cada uno de los K componentes (una fila por pez), y `orestias_admix.K.P`, con las frecuencias alélicas estimadas de cada componente.

### 3.4. ¿Cuál es el K óptimo?

```bash
grep "CV error" admix_seed*/log_K*.out
grep "^Loglikelihood" admix_seed*/log_K*.out
```

**Anota tus resultados (las tres semillas):**

| K | CV error semilla 1 | CV error semilla 2 | CV error semilla 3 |
|---|---|---|---|
| 2 | | | |
| 3 | | | |
| 4 | | | |
| 5 | | | |

> **Mira las tres semillas, no solo una.** Si una semilla quedó atrapada en un óptimo local, su CV error sale más alto y su log-verosimilitud más baja (más negativa) que las de las otras. Para cada *K*, quédate con la semilla de **mayor log-verosimilitud**.

Para determinar el número de poblaciones ancestrales (*K*) usamos la **validación cruzada** (*cross-validation*) de ADMIXTURE: el programa oculta una parte de los genotipos, intenta predecirlos con el resto y mide el error. El *K* con **menor CV error** es el que mejor predice los datos sin sobreajustarlos.

**¿Por qué no usamos el ΔK de Evanno?**
El método de Evanno se basa en la tasa de cambio de la verosimilitud ln P(D) entre valores sucesivos de *K*, calculada por STRUCTURE mediante MCMC. ADMIXTURE usa máxima verosimilitud con un algoritmo de optimización rápida, y para elegir *K* su método propio es la validación cruzada.

> **Para pensar:**
> - ¿El CV error tiene un mínimo claro, o hay varios *K* con valores parecidos?
> - El *K* con menor error no es "la verdad": es el modelo que mejor predice los datos. ¿Qué información adicional te ayuda a decidir (PCA, F<sub>ST</sub>, geografía)?
> - ¿Qué agrupa ADMIXTURE con *K* = 2 y *K* = 3? Mirar varios *K* a la vez muestra la estructura **jerárquica** de los datos.

<details>
<summary><b>Resultados de la prueba del taller</b></summary>

- Con K = 2 y K = 3 las tres semillas llegaron prácticamente a la misma solución: el resultado es estable.
- Con **K = 4, una de las semillas quedó atrapada en un óptimo local**: su log-verosimilitud fue mucho más baja que la de las otras dos, y su CV error, más alto que el de K = 3. **Si solo hubiéramos mirado esa semilla, habríamos elegido K = 3.** Las otras dos semillas coincidieron y dieron el menor CV error de todos.
- Con K = 5 el CV error subió otra vez y las semillas difirieron un poco entre sí: el modelo empieza a sobreajustar.
- **K óptimo = 4**, usando una de las semillas de mayor log-verosimilitud. K = 3 quedó cerca: el mínimo no es muy marcado, y por eso conviene apoyarse en el PCA (tres PCs informativos → cuatro grupos) y en la biología (cuatro especies).

</details>

---

## Descargar los resultados

### Si usaste el `sbatch` (recomendado)

Todo lo que necesitas quedó en una sola carpeta, `descarga_04/`, ordenada igual que tu `Day03_local`: `datos/` (los resultados del clúster) y `figuras/04_estructura/` (los gráficos ya hechos en R). Descarga **la carpeta completa** y copia su contenido dentro de `Day03_local`:

- **Con VS Code:** clic derecho sobre `descarga_04` → **Download...** → elige `Day03_local`. Luego mueve `datos/04_estructura` y `figuras/04_estructura` a las carpetas del mismo nombre de `Day03_local`.
- **Con la terminal**, abierta dentro de `Day03_local` (cambia las dos `studentXX`):

*Windows (PowerShell):*

```powershell
scp -P 4603 -r "studentXX@leftraru1.nlhpc.cl:/home/courses/studentXX/Day03/Resultados_Estudiante/descarga_04/*" .
```

*Mac, Linux o WSL:*

```bash
rsync -av -e "ssh -p 4603" studentXX@leftraru1.nlhpc.cl:/home/courses/studentXX/Day03/Resultados_Estudiante/descarga_04/ ./
```

Abre las figuras de `figuras/04_estructura/` y responde las preguntas de cada script. Si quieres modificar un gráfico (por ejemplo, otro *K* en ADMIXTURE), corre el script en RStudio: los datos ya están en `datos/04_estructura/`.

> Si el `.out` dice `No encontré R en el clúster` o algún script de R falló, la carpeta `descarga_04/datos/` igual quedó completa: descárgala y corre los scripts en RStudio, como en las guías anteriores.

### Si corriste los comandos uno por uno

Descarga con VS Code (clic derecho → **Download...**; ver la sección 5 de `00_configuracion_cluster.md`) a la carpeta `Day03_local\datos\04_estructura` de tu computador:

- **F<sub>ST</sub>:** `FST_Antigua_Ascotan_Carcote.weir.fst`, `FST_Antigua_Ascotan_Carcote.log`, `FST_Reciente_Lauca_Chungara.weir.fst` y `FST_Reciente_Lauca_Chungara.log`.
- **d<sub>XY</sub>:** `orestias_dxy.txt`, dentro de `pixy_resultados/` (descarga el archivo, no la carpeta).
- **PCA:** `orestias_pca_results.eigenvec` y `orestias_pca_results.eigenval`.
- **ADMIXTURE:** `orestias_admix.fam` y las carpetas **completas** `admix_seed1/`, `admix_seed2/` y `admix_seed3/` (clic derecho sobre cada carpeta → **Download...**). Aquí sí se descargan las carpetas: el script las busca dentro de `datos/04_estructura/`.

<details>
<summary><b>Alternativa sin VS Code: descargar con la terminal (scp o rsync)</b></summary>

Úsala si VS Code no se conecta. Son dos pasos (más detalles en la sección 5 de `00_configuracion_cluster.md`).

**1. En el clúster:** junta en una sola carpeta, `descarga_04`, todo lo que hay que bajar, con la misma organización que tendrá en `Day03_local\datos`:

```bash
cd ~/Day03/Resultados_Estudiante
mkdir -p descarga_04/04_estructura
cp FST_*.weir.fst FST_*.log pixy_resultados/orestias_dxy.txt descarga_04/04_estructura/
cp orestias_pca_results.eigen* orestias_admix.fam descarga_04/04_estructura/
cp -r admix_seed1 admix_seed2 admix_seed3 descarga_04/04_estructura/
ls -R descarga_04
```

**2. En tu computador** (no en el clúster): abre una terminal **dentro de tu carpeta `Day03_local`** y corre el comando de tu sistema. Cambia las dos `studentXX` por tu usuario y escribe tu contraseña cuando la pida.

*Windows (PowerShell):*

```powershell
mkdir -Force datos
scp -P 4603 -r "studentXX@leftraru1.nlhpc.cl:/home/courses/studentXX/Day03/Resultados_Estudiante/descarga_04/*" datos\
```

*Mac, Linux o WSL:*

```bash
mkdir -p datos
rsync -av -e "ssh -p 4603" studentXX@leftraru1.nlhpc.cl:/home/courses/studentXX/Day03/Resultados_Estudiante/descarga_04/ datos/
```

Al terminar, revisa que los archivos estén en `Day03_local\datos\04_estructura`, con las carpetas `admix_seed1` a `admix_seed3` adentro.

</details>

Luego corre en RStudio: `04b_FST_Orestias.R`, `04c_PCA_Orestias.R` y `04d_Admixture_Orestias.R`.

**¿Qué hace cada script?** Las figuras quedan en `figuras/04_estructura/`.

`04b_FST_Orestias.R`: diferenciación y divergencia entre los dos pares de especies.

| Sección | Qué calcula o grafica | Figura o archivo |
|---|---|---|
| 2. F<sub>ST</sub> global | Lee el F<sub>ST</sub> ponderado de cada par desde los `.log` | (consola) |
| 3. Densidad | Distribución del F<sub>ST</sub> por SNP de ambos pares, con su F<sub>ST</sub> global | `FST_Densidad_Orestias.png` |
| 4. Paisaje genómico | F<sub>ST</sub> de cada SNP a lo largo de los 50 scaffolds con más SNPs | `FST_por_sitio.png` |
| 5. Sitios extremos | Cuántos SNPs tienen F<sub>ST</sub> = 1 (diferencias fijas) y la lista del 1% más alto | `FST_top1pct_sitios.csv` |
| 6. d<sub>XY</sub> | d<sub>XY</sub> de cada par (de pixy) y las razones antiguo/reciente de F<sub>ST</sub> y d<sub>XY</sub> | `Divergencia_FST_dXY.csv`, `Divergencia_FST_dXY.png` |
| | d<sub>XY</sub> en ventanas de 100 kb | `dXY_ventanas.png` |

`04c_PCA_Orestias.R`: PCA a partir de los archivos de PLINK (`.eigenvec`, `.eigenval`).

| Sección | Qué calcula o grafica | Figura |
|---|---|---|
| 2. Varianza | Autovalor de los primeros 10 PCs y % de la varianza total de cada PC | `PCA_autovalores.png` |
| 3. PC1 vs PC2 | Cada pez es un punto, coloreado por población | `PCA_Orestias_PC1_PC2.png` |
| 4. PC2 vs PC3 | Estructura más fina, que no se ve en los dos primeros ejes | `PCA_Orestias_PC2_PC3.png` |

`04d_Admixture_Orestias.R`: resultados de ADMIXTURE para K = 2 a 5 y las tres semillas.

| Sección | Qué calcula o grafica | Figura |
|---|---|---|
| 1. CV error | CV error de cada corrida (un punto por semilla) y su promedio por K | `CV_Error_Admixture.png` |
| 2. Elegir K | El K con menor CV error y, para cada K, la semilla con mayor log-verosimilitud | (consola) |
| 4. Barplot del K elegido | Proporción de ancestría de cada pez (una barra por pez) | `Orestias_Admixture_K4.png` (según el K elegido) |
| 5. Todos los K | Los barplots de K = 2 a 5 juntos, para ver la estructura jerárquica | `Orestias_Admixture_todos_K.png` |

Cada script termina con preguntas para responder mirando sus gráficos.

---

## Discusión integrada (después de correr los scripts)

Al combinar los tres análisis podemos inferir parte de la historia evolutiva de estas poblaciones.

**1. Coherencia entre PCA y ADMIXTURE.**
¿Qué poblaciones separa el PC1? ¿Coincide con los grupos de ADMIXTURE al *K* óptimo? Si una población aparece en ADMIXTURE como un bloque de un solo color (sin barras de mezcla), y en el PCA forma un grupo compacto y alejado, ambos análisis apuntan a ausencia de flujo génico reciente.

**2. La relación Lauca–Chungará.**
Compara su F<sub>ST</sub> con el de los salares. Si es bastante menor, debería verse en el PCA (poblaciones más cercanas o que solo se separan en el PC2 o PC3) y en ADMIXTURE (probablemente compartirían color con un *K* menor y solo se separarían con un *K* mayor). ¿Lo observas?

**3. Paisaje genómico de F<sub>ST</sub>.**
El gráfico de F<sub>ST</sub> por sitio muestra cómo se distribuye la diferenciación a lo largo de los scaffolds.
- Cuando el F<sub>ST</sub> de fondo es muy alto (como entre salares aislados), la deriva genética por sí sola produce muchos SNPs con F<sub>ST</sub> = 1, así que un sitio con F<sub>ST</sub> alto **no** es por sí mismo evidencia de selección.
- Cuando el F<sub>ST</sub> de fondo es más bajo, los pocos SNPs que llegan a F<sub>ST</sub> cercano a 1 son más llamativos y **podrían** ser candidatos de adaptación local (río vs. lago).
- Para afirmarlo hay que usar métodos de detección de *outliers* que modelen la deriva y la estructura (por ejemplo, pcadapt, BayeScan u OutFLANK) y, idealmente, anotación génica de las regiones.

**4. Divergencia antigua vs. reciente: F<sub>ST</sub> y d<sub>XY</sub>.**
- ¿Qué par de especies tiene mayor F<sub>ST</sub>? ¿Y mayor d<sub>XY</sub>? ¿Coinciden?
- Compara la razón entre los F<sub>ST</sub> de ambos pares con la razón entre sus d<sub>XY</sub>. Si el F<sub>ST</sub> del par antiguo es mucho mayor pero su d<sub>XY</sub> es solo un poco mayor, ¿qué papel juega la diversidad dentro de cada especie (π)? Revisa los π de la guía 03.
- Compara el d<sub>XY</sub> de cada par con la π de sus dos especies (guía 03). ¿En qué par las diferencias **entre** especies son apenas mayores que las diferencias **dentro** de cada especie? ¿Qué te dice eso sobre cuánto de la divergencia ya existía en el ancestro común y cuánto se acumuló después de la separación?
- Con F<sub>ST</sub>, d<sub>XY</sub>, PCA y ADMIXTURE juntos, ¿qué par de especies se separó hace más tiempo? ¿Es coherente con la historia geológica de cada sistema?

**5. Para interpretar F<sub>ST</sub>, d<sub>XY</sub> y π región por región (en un escaneo genómico).**
F<sub>ST</sub> es relativo y d<sub>XY</sub> es absoluto, así que distintos procesos dejan combinaciones distintas. Comparando una región con el resto del genoma:

| Patrón en una región | Explicaciones posibles |
|---|---|
| F<sub>ST</sub> alto y d<sub>XY</sub> alto | Barrera al flujo génico (selección divergente con flujo génico en el resto del genoma), o haplotipos ancestrales que cada población fijó distinto |
| F<sub>ST</sub> alto, d<sub>XY</sub> normal o bajo, π bajo | Selección ligada que reduce la diversidad (selección de fondo o barridos selectivos), sin barrera al flujo génico |
| F<sub>ST</sub> normal o bajo, d<sub>XY</sub> alto, π alto | Selección balanceadora todavía activa en ambas poblaciones, o estructura en la población ancestral |
| d<sub>XY</sub> bajo | Barrido selectivo en la población ancestral o introgresión reciente |

Ningún estadístico basta solo: conviene combinarlos con la tasa de recombinación, la densidad de genes, estimaciones de flujo génico y la función de los genes de cada región (Cruickshank y Hahn 2014, *Molecular Ecology*, https://doi.org/10.1111/mec.12796).


---


