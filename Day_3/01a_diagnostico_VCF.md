# 01. Diagnóstico del VCF posterior al llamado de variantes (RADseq)

Este documento corresponde al **diagnóstico inicial del archivo VCF** generado después del llamado de variantes.
El objetivo es **entender la calidad y estructura de los datos antes de aplicar cualquier filtrado**, algo fundamental en genética de poblaciones, especialmente con datos de representación reducida (ddRADseq / GBS).

> Antes de empezar: debes estar en un nodo de cómputo, con el ambiente `filt_vcf` activo y dentro de `~/Day03/Resultados_Estudiante` (ver `00_configuracion_cluster.md`).

---

## Dos tipos de filtrado

Para genética de poblaciones **no puedes usar el VCF tal cual sale del llamado de variantes**. Es necesario **"limpiarlo"**, y existen dos tipos de filtrado conceptualmente distintos:

### 1. Filtrado de calidad (VCF → Clean VCF)
Su objetivo es eliminar el **ruido técnico** (errores de secuenciación, mapeo deficiente, sitios poco confiables).

Aquí decides:
- qué posiciones del genoma son confiables
- qué genotipos individuales son confiables
- qué individuos tienen datos suficientes
- qué SNPs representan variación biológica real

### 2. Filtrado por ligamiento (LD pruning; Clean VCF → Pruned VCF)
Su objetivo **NO es eliminar errores**, sino cumplir los **supuestos estadísticos** de ciertos modelos (PCA, ADMIXTURE).

Aquí eliminas **redundancia**, no mala calidad.

### ¿Por qué separarlos?

- **Para F<sub>ST</sub> y diversidad genética (π, Ho, He, F<sub>IS</sub>):**
  Se usa el archivo **SIN LD pruning**. Quieres **todos los SNPs posibles** para maximizar la resolución.

- **Para PCA y ADMIXTURE:**
  Se usa el archivo **CON LD pruning**. Si no lo haces, los SNPs ligados (bloques heredados juntos) "pesan" más en el análisis y pueden crear **estructura artificial**: parecería que hay diferenciación poblacional cuando solo hay cercanía física en el cromosoma.

---

## 0. ¿Qué hay dentro de un archivo VCF?

Antes de diagnosticar el VCF, conviene saber leerlo. Un VCF (*Variant Call Format*) es un archivo de texto (aquí comprimido con `bgzip`, por eso termina en `.vcf.gz`) con dos partes: un **encabezado** y una **tabla** con una fila por sitio del genoma.

### El encabezado

Las líneas que empiezan con `##` describen el archivo: qué programa lo generó, qué scaffolds tiene el genoma de referencia y qué significa cada campo. La última línea del encabezado empieza con un solo `#` y tiene los nombres de las columnas.

> **Ojo con el vocabulario.** En las diapositivas del taller ("¿Qué es un VCF?") el esquema separa los **metadatos** (`##`) del **encabezado de columnas** (la línea `#CHROM`). Para bcftools, en cambio, el *header* (`bcftools view -h`) incluye las dos cosas: todos los metadatos más la línea `#CHROM`. Aquí usamos "encabezado" en el sentido de bcftools.

```bash
# ¿Cuántas líneas tiene el encabezado?
bcftools view -h Orestias_15ind_variants.vcf.gz | wc -l

# Las definiciones de los campos (INFO y FORMAT)
bcftools view -h Orestias_15ind_variants.vcf.gz | grep -E "^##(INFO|FORMAT)"

# La línea con los nombres de las columnas
bcftools view -h Orestias_15ind_variants.vcf.gz | tail -n 1
```

¿Por qué el encabezado tiene más de 2.400 líneas? Veamos qué tipo de línea es cada una:

```bash
# Cuenta las líneas del encabezado según su tipo (lo que va entre ## y el primer =)
bcftools view -h Orestias_15ind_variants.vcf.gz | grep "^##" | cut -d "=" -f 1 | sort | uniq -c | sort -k1,1nr
```

Casi todas son líneas `##contig`: **una por cada scaffold del genoma de referencia** (2.394). El resto son unas pocas decenas de líneas que describen el archivo: la versión del formato (`##fileformat`), el genoma de referencia usado, la definición de cada campo `INFO` y `FORMAT`, y los comandos de bcftools que generaron el VCF.

<details>
<summary><b>Resultado de la prueba del taller</b></summary>

El encabezado tiene **2.429 líneas**:

| Tipo de línea | Líneas | Qué describe |
|---|---|---|
| `##contig` | 2.394 | Un scaffold del genoma de referencia (nombre y largo) |
| `##INFO` | 16 | La definición de cada campo de la columna `INFO` |
| `##FORMAT` | 5 | La definición de cada campo por individuo (GT, PL, DP, AD...) |
| `##bcftools...` | 9 | Las versiones y los comandos de bcftools usados (`call`, `concat`, `view`) |
| `##fileformat`, `##reference`, `##FILTER`, `##ALT` | 4 | La versión del formato, el genoma de referencia, los filtros y los alelos alternativos simbólicos |
| `#CHROM` | 1 | Los nombres de las columnas; desde la 10.ª, un pez por columna (60) |
| **Total** | **2.429** | |

(El comando de arriba cuenta solo las líneas `##`, así que no muestra la línea `#CHROM`; `wc -l` sí la cuenta.)

</details>

Cada línea `##contig` da el nombre y el largo de un scaffold, por ejemplo:

```bash
# -m 3: grep se detiene tras las 3 primeras coincidencias
bcftools view -h Orestias_15ind_variants.vcf.gz | grep -m 3 "^##contig"
```

> **¿Por qué el VCF lista todos los scaffolds, aunque muchos no tengan ningún SNP?** Porque el encabezado describe el genoma de referencia contra el que se llamaron las variantes, no solo las variantes encontradas. Con esa lista, los programas saben qué scaffolds existen, en qué orden van y cuánto mide cada uno. Eso les sirve para ordenar e indexar el archivo, comprobar que dos VCF usan la misma referencia antes de combinarlos y dividir el genoma en ventanas (como hace pixy en la guía 03). Un genoma ensamblado en cromosomas tendría unas pocas decenas de líneas `##contig`; este tiene miles porque está ensamblado hasta scaffolds.

### Las columnas

Cada fila es un sitio. Las 9 primeras columnas describen el sitio; desde la 10 en adelante hay **una columna por individuo**:

| Columna | Qué contiene |
|---|---|
| `CHROM`, `POS` | Scaffold y posición en el genoma de referencia |
| `ID` | Identificador del sitio (aquí vacío: `.`) |
| `REF` | Base del genoma de referencia |
| `ALT` | Alelo(s) alternativo(s) encontrado(s) en las muestras (`.` si no hay ninguno) |
| `QUAL` | Confianza en que el sitio es variable (escala Phred: 30 = 1 en 1000 de error) |
| `FILTER` | Filtros aplicados (`.` si no se aplicó ninguno) |
| `INFO` | Información del sitio completo, por ejemplo `DP` (profundidad total) o `AC`/`AN` (copias del alelo alternativo / total de alelos) |
| `FORMAT` | El orden de los campos que vienen en cada columna de individuo |
| `ASC02`, `ASC03`, ... | El genotipo de cada individuo, con los campos en el orden de `FORMAT` |

#### Ver los primeros sitios del VCF

Para que quepan en la pantalla, mostramos solo los 3 primeros sitios y las columnas 1 a 11 (las 9 fijas y los 2 primeros peces):

```bash
bcftools view -H Orestias_15ind_variants.vcf.gz 2> /dev/null | head -n 3 | cut -f 1-11
```

Qué hace cada parte:

| Parte | Qué hace |
|---|---|
| `bcftools view -H` | Muestra el VCF **sin** el encabezado (`-H`), solo las filas de sitios |
| `2> /dev/null` | Esconde un aviso inofensivo (`cannot write to (null)`) que aparece porque `head` corta la salida antes de que bcftools termine |
| `head -n 3` | Se queda con las 3 primeras filas |
| `cut -f 1-11` | Se queda con las columnas 1 a 11 (las columnas del VCF están separadas por tabulaciones) |

Deberías ver algo así (la terminal puede partir las líneas largas en dos):

```
scaffold_0  880   .  T  G     19.7528  .  DP=1;SGB=-0.0042;MQ0F=0;AC=2;AN=2;DP4=0,0,1,0;MQ=42               GT:PL:DP:AD:GQ  ./.:0,0,0:0:0,0:0  ./.:0,0,0:0:0,0:0
scaffold_0  6433  .  A  AGGG  19.7525  .  INDEL;IDV=2;IMF=1;DP=2;...;AC=2;AN=2;DP4=0,0,2,0;MQ=23          GT:PL:DP:AD:GQ  ./.:0,0,0:0:0,0:0  ./.:0,0,0:0:0,0:0
scaffold_0  6942  .  T  C     5.97833  .  DP=1;SGB=-0.0042;MQ0F=0;AC=2;AN=2;DP4=0,0,0,1;MQ=42               GT:PL:DP:AD:GQ  ./.:0,0,0:0:0,0:0  ./.:0,0,0:0:0,0:0
```

**Leamos la primera fila, columna por columna:**

| Columna | Valor | Qué significa |
|---|---|---|
| `CHROM` | `scaffold_0` | El sitio está en el scaffold 0 del genoma de *O. ascotanensis* |
| `POS` | `880` | En la posición 880 de ese scaffold |
| `ID` | `.` | Sin identificador: para *Orestias* no existe un catálogo de SNPs conocidos (ver nota abajo) |
| `REF` | `T` | El genoma de referencia tiene una T |
| `ALT` | `G` | En algún pez se encontró una G |
| `QUAL` | `19.75` | Calidad baja: no llega a 30 (1 error en 1.000) |
| `FILTER` | `.` | Todavía no se aplicó ningún filtro |
| `INFO` | `DP=1` | **Una sola lectura** cubre este sitio, sumando los 60 peces |
| | `AC=2;AN=2` | Solo un pez tiene genotipo (2 copias = 1 pez diploide), y sus 2 copias serían G (`AC=2`)... con una única lectura |
| | `DP4=0,0,1,0` | Cuatro conteos de lecturas de buena calidad, en este orden: REF en hebra + (**0**), REF en hebra − (**0**), ALT en hebra + (**1**), ALT en hebra − (**0**). En todo el sitio hay **una sola lectura**: dice G (el ALT) y está en la hebra + |
| | `MQ=42` | Calidad de mapeo promedio de las lecturas (alta) |
| `FORMAT` | `GT:PL:DP:AD:GQ` | El orden de los campos de cada pez (los vemos en la sección siguiente) |
| `ASC02`, `ASC03` | `./.:0,0,0:0:0,0:0` | Estos dos peces (los primeros de las 60 columnas) no tienen datos en este sitio (`./.`, 0 lecturas). La única lectura, la de la G, viene de **otro** pez, más a la derecha en la misma fila |

> **¿Y en una especie modelo?** En humanos, ratón, vacuno o arroz existen bases de datos públicas de variantes ya conocidas. La más usada es **dbSNP**, donde cada SNP descrito tiene un identificador `rs` (*reference SNP*) seguido de un número. Si el VCF se anota con esa base (por ejemplo, con `bcftools annotate`), la columna `ID` muestra ese código en vez del punto. Así, una fila de un VCF humano podría verse así:
>
> ```
> chr1  169549811  rs6025  C  T  ...
> ```
>
> `rs6025` es una variante del gen del factor V de la coagulación, conocida como factor V Leiden. Con ese código cualquiera puede buscarla en dbSNP o en la literatura y encontrar todo lo que se sabe de ella (frecuencia en distintas poblaciones, efectos asociados, etc.). Los SNPs nuevos, que no están en la base, quedan con `.` también en humanos. En *Orestias* todos nuestros SNPs son "nuevos", porque nadie los ha catalogado: por eso la columna está vacía.

> **Para pensar:** ¿confiarías en este SNP? Toda la evidencia de que existe es **una lectura en un pez**. Podría ser un error de secuenciación.

<details>
<summary><b>Respuesta</b></summary>

No. Una sola lectura no permite distinguir un SNP real de un error de secuenciación, y además su `QUAL` (19,75) está bajo 30. Este sitio no sobrevivirá al filtrado de la guía 02: lo eliminan `--minQ 30` (calidad), `--minDP 3` (el único genotipo tiene 1 lectura y pasa a ser dato faltante) y `--max-missing 0.5` (59 de 60 peces sin datos).

</details>

Las otras dos filas son parecidas: una o dos lecturas en total y `QUAL` bajo. La segunda, además, no es un SNP sino un **indel** (`INDEL` en `INFO`; `ALT` = `AGGG` es una inserción de tres G después de la A). **Así se ve un VCF crudo:** muchos sitios casi sin información, que eliminaremos al filtrar en la guía 02 (`--minQ`, `--minDP`, `--max-missing` y quedarnos solo con SNPs).

> **¿Qué significan los otros campos de `INFO`** (`SGB`, `MQ0F`, `IDV`...)? Cada uno está definido en el encabezado. Por ejemplo:
> ```bash
> bcftools view -h Orestias_15ind_variants.vcf.gz | grep -E "^##INFO=<ID=(DP4|SGB|MQ0F),"
> ```

#### Buscar un SNP bien respaldado

Ahora pidámosle a bcftools un sitio con buena evidencia: un SNP (`-v snps`) con calidad ≥ 30, más de 500 lecturas en total y el alelo alternativo en al menos 20 copias (`AC`), para que haya heterocigotos. Mostramos 6 peces (columnas 10 a 15):

```bash
bcftools view -H -v snps -i 'QUAL>=30 && INFO/DP>500 && INFO/AC>=20' Orestias_15ind_variants.vcf.gz 2> /dev/null | head -n 1 | cut -f 1-15
```

- `-v snps`: solo SNPs (deja fuera los indels).
- `-i '...'`: *include*, solo los sitios que cumplen la condición. `INFO/DP` y `INFO/AC` son los campos `DP` y `AC` de la columna `INFO`.

Compara esta fila con las anteriores: `QUAL` en los miles, `DP` en los miles y peces con genotipos de verdad (`0/1`, `1/1`). Lo leeremos en detalle en la sección siguiente.

### Los campos de cada genotipo

En estos datos la columna `FORMAT` es `GT:PL:DP:AD:GQ`, así que cada pez tiene cinco valores separados por `:` en ese orden (por ejemplo `0/1:45,0,52:9:4,5:44`). Así se lee cada campo:

| Campo | Significado | Ejemplo |
|---|---|---|
| `GT` | Genotipo: `0` = alelo REF, `1` = alelo ALT. `0/0` homocigoto REF, `0/1` heterocigoto, `1/1` homocigoto ALT, `./.` dato faltante | `0/1` |
| `PL` | Verosimilitud de cada genotipo posible (0/0, 0/1, 1/1) en escala Phred: el **0** marca el más probable | `45,0,52` |
| `DP` | Lecturas que cubren el sitio en este individuo | `9` |
| `AD` | Lecturas que apoyan cada alelo (REF, ALT) | `4,5` |
| `GQ` | Calidad del genotipo: confianza en que el `GT` asignado es el correcto (Phred) | `44` |

**Un ejemplo resuelto.** Volvamos al SNP bien respaldado: `scaffold_0`, posición 250358, `REF` = C, `ALT` = T, `QUAL` = 5239 e `INFO` con `AC=47;AN=120`. Sus 6 primeros peces son:

```
0/1:162,0,182:27:16,11:127   0/1:105,0,179:16:11,5:106   1/1:228,102,0:34:0,34:97
1/1:227,81,0:27:0,27:76      0/1:175,0,182:32:16,16:127  0/1:177,0,64:22:4,18:68
```

El primer pez tiene `0/1:162,0,182:27:16,11:127`:

- `GT` = `0/1`: heterocigoto, tiene una copia de C y una de T.
- `PL` = `162,0,182`: el 0 está en el medio, así que 0/1 es el genotipo más probable; 0/0 es 10<sup>16,2</sup> veces menos probable y 1/1, 10<sup>18,2</sup> veces.
- `DP` = 27 lecturas, `AD` = `16,11`: 16 lecturas dicen C y 11 dicen T, una proporción cercana a la mitad, como se espera en un heterocigoto.
- `GQ` = 127: altísima confianza en el genotipo.

Y del sitio completo: `AN` = 120 (60 peces × 2 copias) y `AC` = 47, es decir, el alelo T aparece en 47 de las 120 copias.

**Ahora tú.** Lee los otros cinco peces:

- ¿Cuántos heterocigotos y cuántos homocigotos hay entre los 6 peces? ¿Qué frecuencia tiene el alelo T en el sitio completo (`AC`/`AN`)?
- Compara el quinto pez (`AD` = `16,16`) con el sexto (`AD` = `4,18`). Ambos son `0/1`, pero ¿en cuál confías más? Mira `PL` y `GQ`: ¿qué otro genotipo es "el segundo candidato" para el sexto pez?

<details>
<summary><b>Respuesta</b></summary>

- **4 heterocigotos** (peces 1, 2, 5 y 6) y **2 homocigotos para T** (`1/1`, peces 3 y 4). Ninguno de estos 6 es `0/0`. En el sitio completo, la frecuencia de T es `AC`/`AN` = 47/120 ≈ **0,39**.
- Confías más en el **quinto pez**: `AD` = `16,16` es exactamente la mitad de cada alelo, como se espera en un heterocigoto, y su `GQ` es 127. El sexto tiene **desbalance alélico** (`4,18`: solo 4 lecturas con C). En su `PL` (`177,0,64`) el segundo valor más bajo es el de `1/1` (64): ese es el "segundo candidato", apenas 10<sup>6,4</sup> veces menos probable que `0/1` (en el quinto pez la diferencia es de 10<sup>17,5</sup>), y por eso su `GQ` baja a 68. Igual es un genotipo confiable, pero si hubiera tenido menos lecturas, esas 4 lecturas con C podrían no haber aparecido y el pez se habría leído como `1/1`.

</details>

> **Para pensar:**
> - Un pez tiene `DP` = 2 y `GT` = `0/0`. ¿Qué tan seguro estás de que no es heterocigoto? (Pista: si fuera `0/1`, ¿cuál es la probabilidad de leer dos veces el mismo alelo por azar?)
> - Un pez tiene `AD` = `18,1`. ¿Qué genotipo le asignarías? ¿Qué podría ser esa única lectura con el alelo ALT?
> - Estas preguntas son la base de los filtros `--minDP` (profundidad mínima por genotipo) y `--minQ` (calidad mínima del sitio) de la guía 02.

<details>
<summary><b>Respuesta</b></summary>

- **`DP` = 2 y `0/0`:** poco seguro. Si el pez fuera heterocigoto, cada lectura tiene un 50% de probabilidad de venir de cada alelo, así que la probabilidad de que las dos lecturas muestren el mismo alelo es 2 × (½)² = **50%**: es como lanzar una moneda. Con 3 lecturas baja a 25%, con 5 a 6% y con 10 a 0,2%. Por eso usaremos `--minDP 3`: los genotipos con menos lecturas son poco confiables y tienden a convertir heterocigotos en homocigotos (lo que subestima H<sub>o</sub> e infla F<sub>IS</sub>).
- **`AD` = `18,1`:** casi seguro `0/0`. En un heterocigoto esperaríamos cerca de la mitad de las lecturas con cada alelo, no 1 de 19 (5%). Esa única lectura con el alelo ALT probablemente es un error de secuenciación, una lectura mal mapeada que viene de otra parte del genoma o, más raramente, contaminación.

</details>

### El VCF con todos los sitios

En la guía 03 usaremos otro VCF, que además de los SNPs incluye los **sitios invariantes**. Ahí `ALT` es `.` y todos los peces son `0/0`:

```bash
bcftools view -H Orestias_allsites_filtered.vcf.gz 2> /dev/null | head -n 3 | cut -f 1-11
```

¿Por qué necesitaríamos guardar sitios donde no hay ninguna variación? Lo veremos al calcular π.

<details>
<summary><b>Respuesta</b></summary>

π es el número promedio de diferencias **por sitio** entre dos secuencias: se calcula como diferencias / sitios comparados. Los sitios invariantes no aportan diferencias, pero sí forman parte del denominador. Si los dejáramos fuera, dividiríamos solo por los sitios variables y π saldría inflado: en estos datos, unas **145 veces** más alto (hay ~145 sitios invariantes por cada SNP), y no se podría comparar con otros estudios. Lo mismo vale para d<sub>XY</sub> (guía 04).

</details>

---

## 1. Primera mirada al VCF

### ¿Cuántos sitios variantes hay?

```bash
bcftools view -H Orestias_15ind_variants.vcf.gz | wc -l
```

Este número incluye SNPs de buena calidad, SNPs de baja calidad, sitios presentes en muy pocos individuos, indels y sitios multialélicos.

**Anota tu resultado:** ______ sitios

### ¿Qué tipos de variantes hay?

```bash
bcftools stats Orestias_15ind_variants.vcf.gz | grep "^SN"
```

Mira las líneas `number of SNPs`, `number of indels`, `number of multiallelic sites` y `number of multiallelic SNP sites`.

- **SNP:** cambia una sola base por otra (`REF` = `C`, `ALT` = `T`).
- **Indel:** se insertan o eliminan bases (`REF` = `A`, `ALT` = `AGGG`).
- **Sitio multialélico:** cualquier posición con **más de un alelo alternativo** en la columna `ALT` (tres o más alelos en total), sean SNPs, indels o una mezcla. Por ejemplo, `REF` = `A` y `ALT` = `G,AT`: en esa posición hay peces con A, otros con G y otros con una T insertada.
- **SNP multialélico:** un sitio multialélico en el que **todos** los alelos son una sola base, por ejemplo `REF` = `A` y `ALT` = `G,T`. Es un subconjunto de los sitios multialélicos.

Por eso `number of multiallelic SNP sites` es menor o igual que `number of multiallelic sites`. En la guía 02 nos quedaremos solo con **SNPs bialélicos** (dos alelos), porque la mayoría de los métodos (F<sub>ST</sub>, PCA, ADMIXTURE) asumen dos alelos por sitio.

### ¿El VCF tiene profundidad por genotipo (FORMAT/DP)?

Varios filtros que usaremos (`--minDP`, `--site-mean-depth`) necesitan que cada genotipo tenga su profundidad de lectura. Comprobémoslo:

```bash
bcftools view -h Orestias_15ind_variants.vcf.gz | grep "FORMAT=<ID=DP"
```

Si aparece una línea, el campo existe. Si no aparece nada, los filtros de profundidad por genotipo no tendrán efecto (y habría que volver a llamar variantes con `bcftools mpileup -a FORMAT/DP`).

### ¿Cuántos individuos hay?

```bash
bcftools query -l Orestias_15ind_variants.vcf.gz | wc -l
bcftools query -l Orestias_15ind_variants.vcf.gz | head
```

---

## 2. Estadísticos de diagnóstico con VCFtools

```bash
# Crear la carpeta para los resultados
mkdir -p stats_full
VCF="Orestias_15ind_variants.vcf.gz"
PREFIX="stats_full/Orestias_full"
```

### 1. CALIDAD POR SITIO (.lqual)
Calcula el puntaje Phred de calidad para cada variante.
Útil para identificar qué tan confiable es el llamado de cada SNP.

```bash
echo "1/7 Calculando Calidad por sitio..."
vcftools --gzvcf $VCF --site-quality --out $PREFIX
```

### 2. PROFUNDIDAD MEDIA POR SITIO (.ldepth.mean)
Calcula cuántas lecturas (reads) hay en promedio para cada posición genómica, promediando entre individuos.
Ayuda a identificar regiones mal mapeadas (exceso de profundidad) o con poca confianza (baja profundidad).

```bash
echo "2/7 Calculando Profundidad media por sitio..."
vcftools --gzvcf $VCF --site-mean-depth --out $PREFIX
```

### 3. DATOS FALTANTES POR SITIO (.lmiss)
Reporta qué proporción de individuos NO tiene un genotipo para cada variante.
Sirve para eliminar SNPs que solo están presentes en unos pocos individuos.

```bash
echo "3/7 Calculando Datos faltantes por sitio..."
vcftools --gzvcf $VCF --missing-site --out $PREFIX
```

### 4. FRECUENCIA ALÉLICA (.frq)
Calcula la frecuencia de los alelos en cada sitio.
El flag `--max-alleles 2` asegura que solo analicemos sitios bialélicos (más simples para análisis de poblaciones).
Sirve para ver cuántos SNPs tienen alelos muy raros, antes de filtrar por MAF (*minor allele frequency*, la frecuencia del alelo menos común; se explica en detalle en el paso 7 de la guía 02).

```bash
echo "4/7 Calculando Frecuencias alélicas..."
vcftools --gzvcf $VCF --freq2 --out $PREFIX --max-alleles 2
```

### 5. PROFUNDIDAD POR INDIVIDUO (.idepth)
Calcula la profundidad media de lecturas para cada pez individualmente.
Permite identificar si alguna muestra falló en la secuenciación o tiene mucho menos datos que el resto.

```bash
echo "5/7 Calculando Profundidad por individuo..."
vcftools --gzvcf $VCF --depth --out $PREFIX

# La misma medida, pero solo en los sitios con genotipo en al menos el 50% de los peces
vcftools --gzvcf $VCF --max-missing 0.5 --depth --out stats_full/Orestias_compartidos
```

> ¿Por qué dos veces? `--depth` promedia la profundidad de cada pez sobre **todos** los sitios del VCF, incluidos los miles de sitios huérfanos donde ese pez no tiene lecturas (profundidad 0). Así, el promedio sale muy bajo (~2x) aunque los loci que sí secuenció tengan ~30x. El segundo cálculo, solo en sitios compartidos, muestra la profundidad real con que se genotipó a cada pez.

### 6. DATOS FALTANTES POR INDIVIDUO (.imiss)
Reporta cuántos sitios le faltan a cada individuo.
Es crucial para decidir si debemos descartar un individuo completo.

```bash
echo "6/7 Calculando Datos faltantes por individuo..."
vcftools --gzvcf $VCF --missing-indv --out $PREFIX
```

### 7. HETEROCIGOSIDAD POR INDIVIDUO (.het)
Calcula el coeficiente de consanguinidad (F) y la homocigosidad observada/esperada.
Ayuda a detectar contaminación de muestras (exceso de heterocigotos) o individuos con mucho déficit de heterocigotos.

```bash
echo "7/7 Calculando Heterocigosidad por individuo..."
vcftools --gzvcf $VCF --het --out $PREFIX
echo "¡Todo listo! Revisa la carpeta 'stats_full'"
```

> **Ojo con este F:** está calculado sobre el VCF crudo y con las cuatro poblaciones juntas. En la guía 03 veremos por qué este valor **no** es un F<sub>IS</sub> por población. Por ahora lo usaremos solo como control de calidad.

---

Los archivos resultantes se pueden clasificar en dos:

**- Los análisis "por Sitio" (Site):** son para limpiar el genoma. Buscamos las mejores "posiciones" para estudiar.

**- Los análisis "por Individuo" (Indv):** son para limpiar la muestra. Buscamos si algún pez tiene tan mala calidad que nos va a sesgar los resultados (por ejemplo, un pez con mucho missing data hará que perdamos miles de SNPs en el filtrado final).

---

## 3. Vistazo rápido desde la terminal

Mira el archivo de datos faltantes por individuo para ver si hay algún pez que destaque negativamente:

```bash
column -t stats_full/Orestias_full.imiss | head -n 10
```

> **Para pensar:** fíjate en la columna `F_MISS`. ¿Qué proporción de datos le falta, en promedio, a cada individuo? ¿Hay alguno muy distinto del resto?

<details>
<summary><b>Respuesta</b></summary>

En el VCF crudo, todos los peces tienen un `F_MISS` **alto y parecido entre sí**: en la prueba del taller, en promedio a cada pez le faltaba el **91%** de los sitios (`F_MISS` medio = 0,912; rango 0,866–0,925). No significa que sean malas muestras: el VCF crudo está lleno de "sitios huérfanos" que solo uno o pocos peces secuenciaron (ver la sección siguiente). Lo importante es si **algún pez se aleja claramente del resto**; en estos datos, ninguno. Para evaluar a los individuos de forma justa hay que mirarlos en los sitios compartidos: ahí, en nuestra prueba, a cada pez le faltaba solo entre 1,7% y 3,1% de los genotipos (guía 02, paso 4), así que no hubo que eliminar a ninguno.

</details>

Para ordenar a los individuos de **peor a mejor** (de más a menos datos faltantes, es decir, de mayor a menor `F_MISS`), manteniendo el encabezado arriba:

```bash
(head -n 1 stats_full/Orestias_full.imiss; tail -n +2 stats_full/Orestias_full.imiss | sort -k5,5gr) | column -t | head -n 11
```

- `head -n 1` deja el encabezado aparte, y `tail -n +2` toma el resto para ordenarlo.
- `sort -k5,5gr` ordena por la columna 5 (`F_MISS`): `g` la lee como número y `r` invierte el orden (de mayor a menor).
- Para ver primero a los **mejores** (menos datos faltantes), quita la `r`: `sort -k5,5g`.

### ¿Por qué hay tantos datos faltantes en un VCF crudo de RADseq?

Si los datos provienen de secuenciación de representación reducida, es común encontrar valores de `F_MISS` muy altos en el VCF crudo. La razón es que `bcftools mpileup` intenta llamar variantes en todos los lugares donde **al menos un individuo** tiene una lectura. Como RADseq solo secuencia pequeños fragmentos dispersos del genoma, la mayoría de los individuos no tendrá lecturas en muchos de los sitios que sí tiene el individuo de al lado.

Por eso, en este punto, un `F_MISS` alto **no** significa necesariamente que los individuos sean malos: significa que el VCF crudo está lleno de "sitios huérfanos".

> **¿Qué es un "sitio huérfano"?** No es un término técnico estándar: lo usamos en esta guía para un sitio que **solo uno o muy pocos peces secuenciaron**, mientras el resto no tiene ninguna lectura ahí (datos faltantes). Por ejemplo, el primer sitio del VCF (`scaffold_0`, posición 880) tiene una sola lectura en total y solo un pez con genotipo (`AN=2`): los otros 59 peces aparecen como `./.`.
>
> **No es lo mismo que un *singleton*.** Un singleton se define por la **frecuencia del alelo**: el alelo alternativo aparece una sola vez (`AC=1`), aunque todos los peces tengan genotipo. Un sitio huérfano se define por los **datos faltantes**: casi ningún pez tiene genotipo, sea cual sea la frecuencia del alelo. Por ejemplo, un sitio con `AN=120` (los 60 peces genotipados) y `AC=1` es un singleton pero no un sitio huérfano; el sitio 880, con `AN=2`, es huérfano pero no singleton (`AC=2`).
>
> Los sitios huérfanos aparecen por baja cobertura, por loci RAD que solo existen en algunos peces (una mutación en el sitio de corte de la enzima) o por lecturas mal mapeadas. El filtro `--max-missing 0.5` de la guía 02 los elimina.

### ¿Cuántos sitios están compartidos por al menos la mitad de los peces?

Buscamos sitios donde `F_MISS` (columna 6 del archivo `.lmiss`) sea menor o igual a 0.5. `NR>1` salta la línea de encabezado:

```bash
awk 'NR>1 && $6 <= 0.5' stats_full/Orestias_full.lmiss | wc -l
```

**Anota tu resultado:** ______ sitios

> **Para pensar:** compara este número con el total de sitios del VCF. ¿Qué proporción del VCF crudo está realmente compartida entre individuos? ¿Qué pasaría si exigieras que el 90% de los individuos tenga el sitio?

<details>
<summary><b>Respuesta</b></summary>

- Solo una **fracción pequeña** del VCF crudo está compartida por al menos la mitad de los peces. En la prueba del taller fueron **28.543 de 394.222 sitios (~7%)**: el ~93% restante son sitios huérfanos, secuenciados en uno o pocos individuos.
- Si exigieras que el 90% de los peces tenga el sitio (`$6 <= 0.1`), quedarían **26.576** sitios: solo ~2.000 menos (−7%) que con el 50%. La caída es pequeña porque la distribución es bimodal (gráfico 3 de la sección 4): un locus RAD está en casi todos los peces o en casi ninguno, y hay pocos sitios intermedios. El problema no es solo el número: en RADseq, una mutación en el sitio de corte de la enzima hace que el locus desaparezca en los peces que la portan (*allele dropout*). Como eso ocurre más entre especies distintas, un umbral muy exigente eliminaría justamente los loci que faltan en una especie, y dejaría un set sesgado hacia regiones muy conservadas. Por eso usamos un umbral intermedio (50%) más el filtro de datos faltantes **por población** (guía 02, paso 5).

</details>

Este es un buen ejemplo de por qué el filtrado **por sitio** es tan importante en datos RADseq: al pedir sitios compartidos por una fracción de la muestra, eliminas la periferia de datos pobres y te quedas con el "corazón" del dataset. Ojo: estos sitios todavía no son "de alta calidad"; solo están compartidos. Los filtros de calidad, profundidad y MAF de la guía 02 reducirán este número bastante más.

---

## 4. Descargar los resultados y graficarlos en R

Descarga **todos los archivos que están dentro de `stats_full/`** a tu computador con VS Code (ver la sección 5 de `00_configuracion_cluster.md`):

1. En el Explorador de VS Code, abre la carpeta `stats_full` (clic en la flecha a su izquierda).
2. Haz clic en el primer archivo y **Shift+clic** en el último, para seleccionarlos todos.
3. Clic derecho sobre la selección → **Download...** → elige la carpeta `Day03_local\datos\01_diagnostico` de tu computador.

> Descarga **los archivos**, no la carpeta `stats_full` completa: el script de R los busca directamente en `datos/01_diagnostico/`, no en `datos/01_diagnostico/stats_full/`.

4. Descarga también `metadatos_orestias.csv` (está en `Resultados_Estudiante`), pero a la carpeta `Day03_local\datos` (un nivel más arriba, no dentro de `01_diagnostico`). Lo usan todos los scripts de R para saber a qué población pertenece cada pez.

<details>
<summary><b>Alternativa sin VS Code: descargar con la terminal (scp o rsync)</b></summary>

Úsala si VS Code no se conecta. Son dos pasos (más detalles en la sección 5 de `00_configuracion_cluster.md`).

**1. En el clúster:** junta en una sola carpeta, `descarga_01`, todo lo que hay que bajar, con la misma organización que tendrá en `Day03_local\datos`:

```bash
cd ~/Day03/Resultados_Estudiante
mkdir -p descarga_01/01_diagnostico
cp stats_full/* descarga_01/01_diagnostico/
cp metadatos_orestias.csv descarga_01/
ls -R descarga_01
```

**2. En tu computador** (no en el clúster): abre una terminal **dentro de tu carpeta `Day03_local`** y corre el comando de tu sistema. Cambia las dos `studentXX` por tu usuario y escribe tu contraseña cuando la pida.

*Windows (PowerShell):*

```powershell
mkdir -Force datos
scp -P 4603 -r "studentXX@leftraru1.nlhpc.cl:/home/courses/studentXX/Day03/Resultados_Estudiante/descarga_01/*" datos\
```

*Mac, Linux o WSL:*

```bash
mkdir -p datos
rsync -av -e "ssh -p 4603" studentXX@leftraru1.nlhpc.cl:/home/courses/studentXX/Day03/Resultados_Estudiante/descarga_01/ datos/
```

Al terminar, revisa que los archivos estén en `Day03_local\datos\01_diagnostico`, y `metadatos_orestias.csv` en `Day03_local\datos`.

</details>

Luego, en RStudio:

5. Copia a la raíz de `Day03_local` **dos** scripts: `01b_diagnostico_vcf.R` y `00_config_local.R`. El 01b (y todos los scripts de R del taller) empieza con `source("00_config_local.R")`, que define las rutas, la paleta y las funciones comunes: si falta, R da el error *"no fue posible abrir el archivo '00_config_local.R'"*.
6. Abre `Day03_local.Rproj` (o usa **Session > Set Working Directory > To Source File Location**), para que el directorio de trabajo sea `Day03_local`.
7. Abre y corre la copia de `01b_diagnostico_vcf.R` que está en `Day03_local`. El script genera los gráficos en `figuras/01_diagnostico/` e imprime en consola los valores que necesitas para decidir los umbrales.

**¿Qué hace el script?** Lee los archivos de `stats_full/` y grafica la calidad de los datos, primero por sitio y luego por individuo:

| Sección | Qué calcula o grafica | Figura | Para decidir... |
|---|---|---|---|
| 2. Calidad | Distribución de QUAL de los sitios, con una línea en 30 | `1_calidad_sitios.png` | `--minQ` |
| 3. Faltantes por sitio | Proporción de peces sin genotipo en cada sitio (F_MISS) | `3_missing_sitios.png` | `--max-missing` |
| 4. Profundidad por sitio | Profundidad media por sitio, en todos los sitios y solo en los compartidos por ≥ 50% de los peces, con el percentil 95 | `2_profundidad_sitios.png` | `--max-meanDP` |
| 5. Por individuo | Datos faltantes y profundidad de cada pez, por población; imprime los 5 peces con más datos faltantes | `4_missing_individuos.png`, `5_profundidad_individuos.png` | si hay que eliminar individuos |
| 6. F vs faltantes | F de cada pez frente a su proporción de datos faltantes, coloreado por población | `6_F_vs_missing.png` | si los datos faltantes sesgan la heterocigosidad |
| 7. Resumen | Imprime en la consola los valores sugeridos para cada umbral | — | los filtros de la guía 02 |

Al final del script hay preguntas para responder mirando los gráficos.

### Cómo elegir el umbral de profundidad máxima

Con 60 individuos, el `mean_depth` de cada sitio es la profundidad promedio entre individuos. Si un sitio tiene un `mean_depth` de 500x, lo más probable es que sea una zona de ADN repetitivo (donde se pegan lecturas de muchas partes del genoma) o un parálogo (un gen duplicado que se mapea erróneamente en el mismo lugar).

El script calcula los cuantiles de profundidad de dos formas:

1. **Sobre todos los sitios del VCF crudo.** Aquí la distribución está "inflada en ceros": la gran mayoría son sitios huérfanos con profundidad media cercana a cero, así que la mediana cae al suelo.
2. **Solo sobre los sitios compartidos por al menos el 50% de los individuos.** Estos son los sitios que van a sobrevivir al filtrado, así que su distribución es la que realmente importa para elegir el máximo.

> **Para pensar:** ¿en cuál de las dos distribuciones tiene más sentido buscar el cuantil 95% para definir `--max-meanDP`? ¿Qué valor obtuviste? ¿Lo redondearías hacia arriba o hacia abajo, y por qué?

<details>
<summary><b>Respuesta</b></summary>

- En la de los **sitios compartidos**. La distribución de todos los sitios está dominada por sitios huérfanos con profundidad cercana a cero, que de todas formas se eliminarán, así que su cuantil 95% queda muy bajo y cortaría sitios buenos.
- En nuestra prueba, el cuantil 95% en los sitios compartidos fue **42,6x**.
- Lo redondeamos **hacia arriba, a 43**: el cuantil 95% ya es un corte arbitrario, y redondear hacia arriba conserva los sitios que están justo en el borde en vez de descartarlos. La diferencia entre 42 y 43 es mínima; lo importante es que el umbral elimine la cola de sitios con profundidad excesiva (posibles repeticiones o parálogos), no el valor exacto.

</details>

**Mínimo de profundidad:** en vez de un mínimo alto por sitio, en la guía 02 usaremos un mínimo **por genotipo** (`--minDP`): cada genotipo individual con muy pocas lecturas se transforma en dato faltante. Esto es clave en RADseq, porque un heterocigoto leído con solo 1–2 lecturas se llama fácilmente como homocigoto, lo que **subestima la heterocigosidad e infla F<sub>IS</sub>**.

**Anota tus umbrales:**
- `--max-meanDP`: ______
- `--minDP` (por genotipo): ______ (sugerencia: 3–5)

---


