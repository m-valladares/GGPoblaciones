# 02. Filtrado secuencial del VCF

Vamos a hacer un **filtrado secuencial**: limpiar el set de datos paso a paso y anotar cuántos sitios quedan después de cada filtro. Así sabes **qué filtro es responsable de qué pérdida**, algo que siempre conviene reportar en la sección de métodos de un paper.

Al final tendremos **tres archivos**, cada uno para un tipo de análisis:

| Archivo | Filtros | Se usa para |
|---------|---------|-------------|
| `Orestias_div.recode.vcf` | Calidad, profundidad, missing (sin MAF) | Diversidad: Ho, He, F<sub>IS</sub>, π |
| `Orestias_maf.recode.vcf` | Lo anterior + MAF | F<sub>ST</sub> |
| `Orestias_FINAL_PCA.vcf` | Lo anterior + LD pruning | PCA y ADMIXTURE |

En cada paso, VCFtools imprime una línea como `After filtering, kept X out of a possible Y Sites`. **Anótala en la tabla de abajo.**

> **¿Y los `Warning: Expected at least 2 parts in INFO entry...`?** Puedes ignorarlos. VCFtools 0.1.17 lee mal las descripciones del encabezado que tienen una coma dentro de las comillas (por ejemplo, `"Segregation based metric, http://..."`). Solo afecta a cómo lee el texto de la descripción: los datos y los filtros quedan bien.

| Paso | Filtro | Sitios que quedan |
|------|--------|-------------------|
| — | VCF crudo | |
| 0 | Solo SNPs bialélicos | |
| 1 | QUAL ≥ 30 | |
| 2 | Profundidad por genotipo (`--minDP`) | (no cambia el número de sitios) |
| 3 | Missing por sitio ≤ 50% | |
| 4 | Eliminación de individuos (individuos que quedan: ___) | |
| 5 | Missing por población | |
| 6 | Profundidad media máxima | |
| 7 | MAF ≥ 0.05 | |
| 8 | LD pruning | |

<details>
<summary><b>Resultados de la prueba del taller (para comparar con los tuyos)</b></summary>

| Paso | Filtro | Sitios que quedan | Eliminados | Archivo |
|------|--------|-------------------|------------|---------|
| — | VCF crudo | 394.222 | — | `Orestias_15ind_variants.vcf.gz` |
| 0 | Solo SNPs bialélicos | 377.410 | 16.812 (4%) | `step0_snps` |
| 1 | QUAL ≥ 30 | 244.016 | 133.394 (35%) | `step1_qual` |
| 2 | Profundidad por genotipo (`--minDP 3`) | 244.016 | 0 (solo cambia genotipos a faltantes) | `step2_gdp` |
| 3 | Missing por sitio ≤ 50% | 23.986 | 220.030 (90%) | `step3_missing` |
| 4 | Eliminación de individuos (individuos que quedan: 60) | 23.986 | 0 | `step4_ind` |
| 5 | Missing por población | 22.796 | 1.190 (5%) | `step5_popmiss` |
| 6 | Profundidad media máxima (43x) | 21.682 | 1.114 (5%) | `Orestias_div` (diversidad) |
| 7 | MAF ≥ 0.05 | 11.723 | 9.959 (46%) | `Orestias_maf` (F<sub>ST</sub>) |
| 8 | LD pruning | 6.939 | 4.784 (41%) | `Orestias_FINAL_PCA` (PCA y ADMIXTURE) |

Los porcentajes son respecto del paso anterior. Si tus números son distintos, revisa que hayas usado los mismos umbrales (sobre todo `MAXDP` en el paso 6).

</details>

> `--recode-INFO-all` conserva la información de la columna INFO en cada archivo intermedio, para no perderla en el camino.

---

## Paso 0: Quedarnos solo con SNPs bialélicos

Los análisis de genética de poblaciones que usaremos trabajan con SNPs de dos alelos. Los indels (inserciones/deleciones) se llaman con menos precisión en datos de lecturas cortas, y los sitios multialélicos no son aceptados por PLINK ni ADMIXTURE. Los sacamos al principio para que todos los filtros siguientes trabajen sobre el mismo tipo de variante.

```bash
vcftools --gzvcf Orestias_15ind_variants.vcf.gz \
  --remove-indels --min-alleles 2 --max-alleles 2 \
  --recode --recode-INFO-all --out step0_snps
```

## Paso 1: Filtro de calidad del sitio (el "ruido")

Eliminamos los sitios donde el llamador de variantes no está seguro de que exista una variante.

```bash
vcftools --vcf step0_snps.recode.vcf --minQ 30 \
  --recode --recode-INFO-all --out step1_qual
```

> **Para pensar:** ¿qué proporción de los SNPs eran de mala calidad?

<details>
<summary><b>Respuesta</b></summary>

Se calcula comparando el número de SNPs antes y después del filtro (la última línea de VCFtools, `kept X out of a possible Y Sites`): proporción eliminada = 1 − (SNPs en `step1_qual` / SNPs en `step0_snps`).

En la prueba del taller: el VCF crudo tenía 394.222 sitios; el paso 0 dejó **377.410 SNPs bialélicos** (se fueron ~16.800 indels y sitios multialélicos, ~4%) y el paso 1 dejó **244.016**. Proporción eliminada = 1 − 244.016 / 377.410 = **0,353**: cerca de **un tercio** de los SNPs (133.394) tenía QUAL < 30.

Es una proporción **importante**, como ya se veía en el gráfico de calidad de la guía 01: hay un grupo grande de sitios bajo QUAL 30, separado del resto por un valle. La mayoría son sitios huérfanos, sostenidos por una o dos lecturas, y por eso el llamador de variantes no puede estar seguro de que sean SNPs reales. Eliminarlos no es perder información: es quitar sitios que agregarían ruido a todos los análisis.

</details>

## Paso 2: Filtro de profundidad por genotipo

Este filtro **no elimina sitios**: transforma en dato faltante cada genotipo individual que tenga menos de `X` lecturas.

¿Por qué importa? Con 1 o 2 lecturas es muy probable que solo se haya leído uno de los dos alelos de un heterocigoto, y el genotipo queda llamado como homocigoto. Si no filtramos, **subestimamos la heterocigosidad y sobrestimamos F<sub>IS</sub>**, justo los estadísticos que queremos interpretar biológicamente.

```bash
vcftools --vcf step1_qual.recode.vcf --minDP 3 \
  --recode --recode-INFO-all --out step2_gdp
```

> **Para pensar:** este paso aumenta la cantidad de datos faltantes. ¿Por qué conviene hacerlo **antes** del filtro de missing?

<details>
<summary><b>Respuesta</b></summary>

Porque el filtro de datos faltantes (paso 3) debe evaluar los genotipos que **realmente vamos a usar**.

Si lo hiciéramos al revés, un sitio podría pasar el paso 3 con todos sus peces genotipados, pero muchos de ellos con 1 o 2 lecturas. Al aplicar después `--minDP 3`, esos genotipos se volverían datos faltantes y el sitio podría terminar con más de la mitad de los peces sin datos, sin que nadie lo revisara. Con el orden correcto, primero se descartan los genotipos poco confiables y luego se decide qué sitios tienen suficientes genotipos buenos. Por la misma razón, el paso 4 (individuos) también va después: así se evalúa a cada pez por sus genotipos confiables.

</details>

## Paso 3: Filtro de datos faltantes por sitio (el "missingness")

Este es el que más "duele" en RADseq. Conservamos solo los sitios que tienen genotipo en **al menos el 50% de los individuos** (`--max-missing 0.5` significa "como máximo 50% de datos faltantes").

```bash
vcftools --vcf step2_gdp.recode.vcf --max-missing 0.5 \
  --recode --recode-INFO-all --out step3_missing
```

> En la prueba del taller este paso dejó **23.986 de 244.016 SNPs (~10%)**: es, por lejos, el filtro que más sitios elimina. Compáralo con la guía 01: en el VCF crudo había 28.543 sitios compartidos por ≥ 50% de los peces; quedan menos porque ahora solo cuentan los SNPs bialélicos con QUAL ≥ 30 y los genotipos con ≥ 3 lecturas.

**Ajuste de expectativas:** en RADseq de especies silvestres solemos ser más permisivos que en otros tipos de datos. Un `--max-missing 0.9` (exigir el sitio en el 90% de los individuos), que se usa rutinariamente en otros contextos, aquí puede dejarte casi sin variantes. Un umbral de 0.5 es común; 0.25 a veces se usa cuando el objetivo es tener muchos SNPs para filogenia.

**No hay un "botón mágico" de filtrado.** Hay que encontrar el balance entre "sitios muy confiables pero pocos" y "muchos sitios con algunos datos faltantes". En el ejercicio `05_ejercicio_sensibilidad.md` veremos cuánto cambian los resultados según este umbral.

## Paso 4: Revisar y eliminar individuos con pocos datos

En el VCF crudo todos los individuos tenían mucho missing, porque estaba lleno de sitios huérfanos. **Ahora que solo quedan sitios compartidos**, el `F_MISS` por individuo sí refleja la calidad de cada muestra.

En este curso, los 15 peces de cada población ya se eligieron entre los que tenían menos datos faltantes, así que lo esperable es que **ningún individuo** supere el umbral. Igual hacemos la revisión: en tus propios datos es un paso obligatorio. Si eliminas individuos, ten en cuenta que las poblaciones dejan de tener el mismo tamaño de muestra.

```bash
# 1. Recalcular datos faltantes por individuo sobre el VCF ya filtrado
vcftools --vcf step3_missing.recode.vcf --missing-indv --out step3_missing

# 2. Mirar a los peores individuos (mayor F_MISS primero, con el encabezado arriba)
(head -n 1 step3_missing.imiss; tail -n +2 step3_missing.imiss | sort -k5,5gr) | column -t | head -n 11

# 3. Listar los individuos con más de 50% de datos faltantes
awk 'NR>1 && $5 > 0.5 {print $1}' step3_missing.imiss > individuos_eliminar.txt
echo "Individuos a eliminar:"; cat individuos_eliminar.txt

# 4. Eliminarlos
vcftools --vcf step3_missing.recode.vcf --remove individuos_eliminar.txt \
  --recode --recode-INFO-all --out step4_ind
```

> **Para pensar:** ¿cuántos individuos superan el umbral? Si una población perdiera varios individuos, ¿qué consecuencias tendría para las comparaciones entre poblaciones? ¿Usarías el mismo umbral de 50% si tuvieras solo 5 individuos por población?

<details>
<summary><b>Respuesta</b></summary>

- **Ninguno.** En la prueba del taller, después de los pasos 1 a 3 a cada pez le faltaba solo entre 1,7% y 3,1% de los genotipos, muy lejos del 50%. Estos 60 peces ya habían sido seleccionados por tener pocos datos faltantes (los 15 mejores de cada especie).

  | Especie | `F_MISS` medio | Rango |
  |---|---|---|
  | Ascotán | 2,4% | 2,2–2,6% |
  | Carcote | 2,9% | 2,7–3,1% |
  | Chungará | 2,0% | 1,7–2,2% |
  | Lauca | 2,2% | 1,7–2,5% |

- **Un detalle:** los 10 peces con más datos faltantes son todos de **Carcote**. Las diferencias son pequeñas (menos de un punto porcentual) y no cambian ninguna decisión, pero no se explican por la distancia a la referencia (de *O. ascotanensis*): Carcote es la especie hermana de Ascotán, más cercana a la referencia que Lauca y Chungará. Lo más probable es un efecto técnico (calidad del ADN, la librería o la profundidad de secuenciación de esas muestras). Coincide con lo que se ve en la guía 03: Carcote es también la especie con menos sitios genotipados.
- **Si una población perdiera varios individuos**, las poblaciones quedarían con tamaños de muestra distintos. Las estimaciones de esa población serían menos precisas (más error en sus frecuencias alélicas), y algunas medidas dependen directamente del número de individuos, como el número de alelos o de SNPs polimórficos: una población con menos peces parecería menos diversa solo por estar peor muestreada. Por eso, al eliminar individuos, conviene revisar cuántos quedan **por población**, no solo en total.
- **Con 5 individuos por población**, cada pez pesa mucho: perder uno es perder el 20% de la muestra. Probablemente no eliminarías a un individuo con, por ejemplo, 40% de datos faltantes, salvo que se alejara mucho del resto. El umbral no es una regla fija: depende de cuántos individuos tienes, de cuántos sitios te quedan y de qué análisis harás. Lo que siempre hay que buscar son los individuos **atípicos** respecto del resto, y reportar el criterio usado.

</details>

## Paso 5: Datos faltantes por población

**El problema.** El filtro del paso 3 mira a los 60 peces juntos, sin saber a qué población pertenece cada uno. Por eso deja pasar sitios donde los datos faltantes están **concentrados en una sola especie**. Por ejemplo:

| | Ascotán | Carcote | Chungará | Lauca | Total |
|---|---|---|---|---|---|
| Peces con genotipo | 15 | **0** | 15 | 15 | 45 de 60 |
| Datos faltantes | 0% | **100%** | 0% | 0% | 25% |

Para el paso 3 este sitio es excelente (solo 25% de datos faltantes en total), pero en Carcote no hay ningún dato.

**¿Por qué pasa?** En RAD-seq, un locus solo se secuencia si la enzima corta en su sitio de reconocimiento. Si una especie tiene una mutación en ese sitio de corte, el locus desaparece en todos sus peces (*allele dropout*). Esto es más común entre especies más divergentes, así que el patrón de datos faltantes no es al azar: sigue a la historia de las especies.

**¿Por qué es un problema?** Cada análisis compararía conjuntos de sitios distintos en cada especie. La diversidad de Carcote se calcularía sin los loci que perdió, justo los más divergentes; y en el PCA, los datos faltantes concentrados en un grupo pueden separar a ese grupo por sí solos, sin que sea una señal genética real.

**La solución:** eliminar los sitios con más de 50% de datos faltantes **en cualquiera de las cuatro poblaciones**. Así, todo sitio que sobrevive tiene al menos 8 de 15 peces con genotipo en cada especie.

```bash
# 1. Datos faltantes por sitio, calculados por separado en cada población
for POP in Ascotan Carcote Chungara Lauca; do
  vcftools --vcf step4_ind.recode.vcf --keep ${POP}.txt --missing-site --out miss_${POP}
done

# 2. Juntar los sitios con F_MISS > 0.5 en al menos una población
cat miss_*.lmiss | awk '$1 != "CHR" && $6 > 0.5 {print $1"\t"$2}' | sort -u > sitios_missing_pop.txt
wc -l sitios_missing_pop.txt

# 3. Eliminarlos
vcftools --vcf step4_ind.recode.vcf --exclude-positions sitios_missing_pop.txt \
  --recode --recode-INFO-all --out step5_popmiss
```

Qué hace cada parte:

1. **El bucle `for`** repite el mismo comando cuatro veces, una por población. `--keep ${POP}.txt` le dice a VCFtools que use solo los 15 peces de esa población, y `--missing-site` calcula la proporción de datos faltantes de cada sitio. Resultado: cuatro archivos, `miss_Ascotan.lmiss`, `miss_Carcote.lmiss`, etc.
2. **La línea con `awk`** junta los cuatro archivos (`cat`) y se queda con los sitios cuya columna 6 (`F_MISS`) sea mayor que 0,5. `$1 != "CHR"` salta las líneas de encabezado. Imprime el scaffold y la posición de cada sitio, y `sort -u` elimina los repetidos (un sitio puede fallar en más de una población). `wc -l` cuenta cuántos sitios hay en la lista.
3. **`--exclude-positions`** elimina del VCF todos los sitios de esa lista.

En la prueba del taller, este paso eliminó **1.190 sitios** (de 23.986 a 22.796, un 5%): unos pocos, pero no al azar.

¿Qué especie aporta más? Puedes contar los sitios con más de 50% de datos faltantes en cada población:

```bash
for POP in Ascotan Carcote Chungara Lauca; do
  echo -n "$POP: "; awk 'NR>1 && $6 > 0.5' miss_${POP}.lmiss | wc -l
done
```

<details>
<summary><b>Resultado de la prueba del taller</b></summary>

| Población | Sitios con > 50% faltante |
|---|---|
| Ascotán | 400 |
| **Carcote** | **551** |
| Chungará | 350 |
| Lauca | 328 |

- La suma (1.629) es mayor que los 1.190 sitios eliminados porque unos 440 sitios fallan en más de una población a la vez (`sort -u` los cuenta una sola vez).
- **Carcote aporta más**, igual que en el paso 4, donde sus peces eran los que tenían más datos faltantes.
- Las dos especies de salar (Ascotán + Carcote: 951) pierden más sitios que las del Parque Nacional Lauca (678), aunque Ascotán es la especie del genoma de referencia. No es sesgo de referencia; puede ser *allele dropout* propio de cada linaje o un efecto técnico de esas muestras.
- Si no hubiéramos hecho este paso, Carcote se habría analizado con menos peces por sitio que las demás especies.

</details>

> **Nota:** las listas de población pueden contener individuos que eliminaste en el paso 4; VCFtools simplemente los ignora.

## Paso 6: Profundidad media máxima (outliers / parálogos)

Eliminamos los sitios con **demasiadas lecturas**, porque probablemente no son un solo locus.

**¿Por qué un sitio con demasiadas lecturas es sospechoso?** Si un gen está duplicado en el genoma (dos copias muy parecidas, llamadas **parálogos**) o el sitio está en una secuencia repetida, las lecturas de todas las copias se mapean en el mismo lugar del genoma de referencia. Ese sitio acumula el doble (o más) de lecturas que un locus normal. Y si las copias difieren en una base, todos los peces aparecen como "heterocigotos" para una diferencia que en realidad está entre las copias del gen, no entre los peces. Eso inflaría la heterocigosidad y crearía SNPs falsos.

**¿De dónde sale el 43?** De la profundidad media por sitio que graficaste en la guía 01 (`2_profundidad_sitios.png`):

1. La **profundidad media de un sitio** es el número de lecturas que lo cubren, promediado entre los peces que tienen genotipo ahí.
2. Miramos solo los **sitios compartidos** por al menos la mitad de los peces, que son los que sobreviven al filtrado. No usamos todos los sitios del VCF crudo, porque los sitios huérfanos (con profundidad cercana a cero) arrastrarían el valor hacia abajo.
3. En esos sitios compartidos, un locus típico tiene unos **32x** (la mediana; la mitad de los sitios está entre 26x y 37x). Calculamos el **cuantil 95%**: el valor bajo el cual queda el 95% de los sitios. En estos datos es **42,6x**. Los sitios por encima son el 5% con más lecturas, los candidatos a parálogos o repeticiones.
4. Lo redondeamos **hacia arriba, a 43**. El cuantil 95% ya es un corte aproximado, y redondear hacia arriba conserva los sitios que quedan justo en el borde en vez de descartarlos.

> **¿Por qué el 95% y no otro valor?** Es una regla práctica, no una ley: otros estudios usan, por ejemplo, el doble de la mediana o la media más 2–3 desviaciones estándar. Las tres buscan lo mismo: eliminar la cola de sitios con mucha más cobertura que un locus normal. Un parálogo de dos copias tendría unos 64x (el doble de la mediana), muy por encima de 43. En estos datos hay sitios compartidos de hasta 249x. Lo importante es que el umbral **se calcula a partir de tus propios datos**, porque la profundidad depende de cuánto se secuenció: un valor que sirve para este proyecto no sirve para otro.

> En la prueba del taller, este paso dejó **21.682 SNPs** en `Orestias_div` (eliminó 1.114 de 22.796, un 4,9%). Tiene sentido: el umbral es el percentil 95 de la profundidad media, así que corta cerca del 5% de los sitios con más profundidad.
>
> En la prueba del taller, pasar de 50x a 43x eliminó ~800 SNPs (de 23.266 a 22.465, un 3%) en el VCF con todos los sitios que se usa para π.

> Usamos 43 en todo el curso, incluido el VCF con todos los sitios que se usa para calcular π con pixy (guía 03). Así, los SNPs de diversidad y los de π pasan por el mismo filtro.

> **¿Y un mínimo de profundidad por sitio?** No hace falta un filtro aparte (como `--min-meanDP`): la combinación de los pasos 2 y 3 ya cumple esa función, y de forma más precisa.
> 1. El paso 2 (`--minDP 3`) revisa **cada genotipo**: si un pez tiene menos de 3 lecturas en un sitio, su genotipo pasa a ser dato faltante.
> 2. El paso 3 (`--max-missing 0.5`) elimina los sitios a los que les falta más de la mitad de los peces.
>
> Así, un sitio con baja profundidad en general (la mayoría de sus genotipos con 1–2 lecturas) se queda sin datos en la mayoría de los peces y el paso 3 lo elimina. Y un sitio que sobrevive tiene al menos 30 peces con 3 o más lecturas cada uno. La ventaja frente a un mínimo por sitio es que un promedio puede esconder genotipos malos: un sitio con 30 peces a 20x y 30 peces a 1x tiene una media de ~10x y pasaría un mínimo de 5x, pero la mitad de sus genotipos serían poco confiables. Con `--minDP`, esos 30 genotipos de 1x se descartan uno por uno.

```bash
MAXDP=43   # cuantil 95% de la profundidad media en sitios compartidos (guía 01)

vcftools --vcf step5_popmiss.recode.vcf --max-meanDP ${MAXDP} \
  --recode --recode-INFO-all --out Orestias_div
```

**Ya tenemos el set de datos para diversidad genética (He, Ho, π, F<sub>IS</sub>): `Orestias_div.recode.vcf`.**

¿Por qué sin filtro de MAF? Para la diversidad queremos todas las variantes reales, incluidas las raras. El filtro de MAF elimina justamente los alelos poco frecuentes, y eso cambia los valores de heterocigosidad y π (y los hace menos comparables con otros estudios). Lo mismo ocurre con el LD pruning: eliminar SNPs ligados quitaría variantes biológicas reales de la muestra.

## Paso 7: Filtro de alelos menores (MAF)

Para F<sub>ST</sub> y estructura sí aplicamos MAF:

```bash
vcftools --vcf Orestias_div.recode.vcf --maf 0.05 \
  --recode --recode-INFO-all --out Orestias_maf
```

> En la prueba del taller quedaron **11.723 de 21.682 SNPs**: el MAF eliminó 9.959 SNPs, un **46%**. Casi la mitad de los SNPs tiene el alelo menor en menos de 6 de las 120 copias. Es lo esperado: en cualquier población la mayoría de las variantes son raras, y aquí además se suman los alelos privados de una sola especie en baja frecuencia (ver el último apartado de este paso).

### ¿Qué es el MAF?

En un SNP bialélico hay dos alelos. Si contamos todas las copias en la muestra, uno es más común (el **alelo mayor**) y el otro menos común (el **alelo menor**). El **MAF** (*minor allele frequency*, frecuencia del alelo menor) es la frecuencia de ese alelo menos común. Por definición está entre 0 y 0,5.

**Cómo se calcula, con un ejemplo de nuestros datos.** En el SNP `scaffold_0`:250358 (el de la guía 01), los 60 peces suman 120 copias (`AN=120`) y el alelo T aparece en 47 de ellas (`AC=47`):

- Frecuencia de T = 47 / 120 = 0,39
- Frecuencia de C = 73 / 120 = 0,61
- El alelo menor es T, así que **MAF = 0,39**

Ojo: el alelo menor no siempre es el `ALT`. Si un sitio tuviera `AC=100` de `AN=120`, el alelo alternativo sería el común (0,83) y el alelo menor sería el de referencia, con MAF = 0,17.

**Qué hace `--maf 0.05`.** Le dice a VCFtools: "quédate solo con los SNPs cuyo alelo menor esté en al menos el 5% de las copias". Con 60 peces (120 copias), el alelo menor debe aparecer **al menos 6 veces**. Algunos ejemplos:

| Copias del alelo menor (de 120) | MAF | ¿Pasa `--maf 0.05`? |
|---|---|---|
| 1 (un solo pez heterocigoto: un *singleton*) | 0,008 | No |
| 3 | 0,025 | No |
| 6 | 0,05 | Sí, justo |
| 47 (el SNP del ejemplo) | 0,39 | Sí |

El MAF se calcula sobre los genotipos **presentes**: si a un sitio le faltan datos en la mitad de los peces, hay solo 60 copias, y bastan 3 para llegar al 5%.

### ¿Por qué filtrar por MAF?

**1. Los alelos muy raros tienen más errores.** Un error de secuenciación en una lectura de un pez puede llamarse como un SNP que solo existe en ese pez (un singleton). No todos los singletons son errores, pero entre ellos hay mucho más ruido técnico que entre los SNPs compartidos por varios peces. Exigir que el alelo aparezca varias veces elimina gran parte de ese ruido.

**2. Los alelos muy raros casi no informan sobre estructura.** El PCA y ADMIXTURE buscan alelos cuya frecuencia **difiere entre grupos**. Un alelo que solo tiene un pez no dice nada sobre a qué población pertenece; solo agrega ruido que puede apartar a ese pez de su grupo. Con F<sub>ST</sub> pasa algo parecido: un alelo raro tiene, por fuerza, baja frecuencia en todas las poblaciones, así que su F<sub>ST</sub> no puede ser alto (lo verás en la demostración de la guía 05: al subir el MAF, sube el F<sub>ST</sub>).

**3. Por eso usamos dos sets de datos:**
- `Orestias_div` (**sin MAF**) para diversidad (H<sub>o</sub>, π): ahí queremos **todas** las variantes reales, incluidas las raras. Si las quitáramos, la diversidad saldría sesgada hacia arriba y no se podría comparar con otros estudios.
- `Orestias_maf` (**con MAF**) para estructura (F<sub>ST</sub>, PCA, ADMIXTURE).

### Cuidado: el MAF se calcula con las cuatro especies juntas

El filtro no sabe que hay cuatro especies: cuenta las copias de los 60 peces juntos. Piensa en un alelo **que solo existe en una especie** (un alelo privado):

- Si los 15 peces de Carcote son homocigotos para ese alelo (30 copias de 120): MAF = 0,25, se conserva.
- Si está en 5 de las 30 copias de Carcote y en ninguna otra especie: MAF = 5/120 = 0,04, **se elimina**, aunque dentro de Carcote tenga una frecuencia de 17%.

Es decir, un MAF global puede borrar justo los alelos privados de cada especie que estén en frecuencia baja o intermedia. Con `--maf 0.05` el efecto es pequeño; con valores más altos (0,10) es mayor. Por eso, para estructura lo habitual es un MAF entre 0,01 y 0,05, y siempre hay que reportar qué valor se usó.

## Paso 8: LD pruning (solo para PCA y ADMIXTURE)

Necesitamos SNPs **independientes**. Si dejamos SNPs ligados, el PCA y ADMIXTURE pueden mostrar agrupamientos basados en bloques de herencia y no en la historia de las poblaciones.

**1. Cargar PLINK 2**

```bash
ml intel/2022.00
ml PLINK/2.00-linux-avx2
```

PLINK2 necesita que cada variante tenga un nombre único. En muchos VCF la columna `ID` es un punto (`.`) para todos los SNPs, así que usamos `--set-all-var-ids @:#:\$r:\$a` para darle a cada SNP un nombre del tipo `Scaffold:Posición:Ref:Alt` (por ejemplo `Scaffold_1:1045:A:G`).

**2. Identificar SNPs independientes**

```bash
plink2 --vcf Orestias_maf.recode.vcf \
  --double-id --allow-extra-chr \
  --set-all-var-ids @:#:\$r:\$a \
  --indep-pairwise 50kb 1 0.2 \
  --out orestias_pruning
```

- `50kb 1 0.2`: compara pares de SNPs que estén a menos de 50 kb entre sí y, si tienen un r² > 0.2, elimina uno. Usamos una ventana en **kilobases** (y no en número de SNPs) porque en RADseq los SNPs están muy dispersos: una ventana de "50 SNPs" puede abarcar distancias muy distintas según la densidad de loci en cada scaffold.
- El resultado son dos listas: `orestias_pruning.prune.in` (SNPs que se quedan) y `orestias_pruning.prune.out` (SNPs que se eliminan).

```bash
wc -l orestias_pruning.prune.in orestias_pruning.prune.out
head -3 orestias_pruning.prune.in
```

**3. Generar el VCF final para estructura**

```bash
plink2 --vcf Orestias_maf.recode.vcf \
  --double-id --allow-extra-chr \
  --set-all-var-ids @:#:\$r:\$a \
  --extract orestias_pruning.prune.in \
  --export vcf id-paste=iid \
  --out Orestias_FINAL_PCA
```

- `--extract`: conserva solo los SNPs de la lista `prune.in`.
- `--export vcf`: el resultado es un VCF (si no, PLINK crearía archivos binarios `.pgen`). `id-paste=iid` hace que cada pez conserve su nombre (`ASC02`); sin esto, por el `--double-id`, PLINK 2 lo escribe duplicado (`ASC02_ASC02`) y después no coincide con los metadatos.

```bash
# Comprueba los nombres de los peces en el VCF final (deben ser ASC02, ASC03, ...)
grep -m1 "^#CHROM" Orestias_FINAL_PCA.vcf | cut -f 10-13
```

> **Para pensar:** ¿qué porcentaje de los SNPs eliminó el pruning?
>
> El r² se calculó con **las cuatro poblaciones juntas**. Cuando las poblaciones están muy diferenciadas, dos SNPs que están en cromosomas distintos (no ligados) también aparecen correlacionados, simplemente porque ambos tienen frecuencias distintas en cada población. ¿Cómo afectaría esto al número de SNPs eliminados? ¿Qué alternativa se te ocurre?

<details>
<summary><b>Respuesta</b></summary>

- **Porcentaje eliminado:** en la prueba del taller, el pruning pasó de 11.723 a 6.939 SNPs: eliminó **~41%**. Es mucho para datos RAD, donde los loci suelen estar separados por miles de pares de bases.
- **Efecto de calcular r² con las cuatro especies juntas:** la estructura crea correlaciones entre SNPs que no están ligados. Si un SNP tiene el alelo A en las especies de salar y el G en las del Parque Nacional Lauca, y otro SNP, en otro scaffold, tiene el mismo patrón, ambos "se mueven juntos" en la muestra y su r² es alto, aunque se hereden por separado. Por eso el pruning **elimina más SNPs de los necesarios**, y en particular los más diferenciados entre especies, que son justamente los que llevan la señal de estructura. En estos datos el PCA y ADMIXTURE siguen mostrando la estructura con claridad, pero en especies menos diferenciadas este efecto podría debilitarla.
- **Alternativas:**
  1. Calcular el r² **dentro de cada población** (con `--keep` de PLINK, una población a la vez) y eliminar solo los SNPs ligados dentro de las poblaciones.
  2. Usar `--thin` para quedarse con un SNP por locus RAD (ver abajo): no depende de la estructura, porque solo mira la distancia física.
  3. Usar un umbral de r² más permisivo (por ejemplo 0,5), aceptando que quede algo de ligamiento.

</details>

**Alternativa (opcional, para discutir; no es necesario correrla):** en datos RAD, otra estrategia común es conservar **un SNP por locus RAD**, porque los SNPs de un mismo fragmento están casi siempre ligados, y los fragmentos distintos suelen estar lejos entre sí:

```bash
vcftools --vcf Orestias_maf.recode.vcf --thin 1000 \
  --recode --recode-INFO-all --out Orestias_thin1kb
```

`--thin 1000` recorre cada scaffold y conserva un SNP, descartando cualquier otro que esté a menos de 1000 pb de él.

> **¿Por qué 1000 pb y no 100, si las lecturas miden 100 pb?** Por cómo se construye un locus RAD. La enzima SbfI corta el ADN en un punto, y desde ese corte se secuencian lecturas **hacia ambos lados**. Cada sitio de corte produce entonces dos fragmentos pegados, de unas 100 pb cada uno: unas **200 pb** en total, que se heredan juntas. Con `--thin 100` podrías quedarte con un SNP de cada lado del mismo corte, y seguirían ligados.
>
> Usar 1000 pb da margen para que quede **un solo SNP por sitio de corte**, y casi no cuesta SNPs: SbfI reconoce una secuencia de 8 bases, así que corta en promedio una vez cada varias decenas de miles de pares de bases, y dos sitios de corte distintos casi nunca están a menos de 1000 pb. Por eso, entre 200 y 1000 pb el resultado es prácticamente el mismo.
>
> Ojo: `--thin` solo mira la **distancia física**, no el ligamiento real, y se queda con el primer SNP de cada región, no con el más informativo. Loci RAD distintos pero cercanos (a pocos kb) todavía pueden estar en desequilibrio de ligamiento; eso es lo que mide el LD pruning con r² que usamos arriba.


---

## Respaldo (solo si algo falló)

**Si todos los pasos funcionaron, no necesitas esto.** Si algún paso falló o te quedaste sin tiempo, puedes copiar los resultados ya procesados por el equipo docente y seguir con la guía 03:

```bash
cp -r /home/courses/student29/Day03/Results/ ~/Day03/Resultados_Estudiante/Respaldo/
```

## Limpieza (opcional)

Los VCF intermedios de los pasos 0 a 5 (`step0_snps.recode.vcf`, `step1_qual.recode.vcf`, etc.) ya no se usan y ocupan espacio. Cuando termines el día, puedes comprimirlos todos de una vez:

```bash
gzip step*.recode.vcf
```

El asterisco (`*`) es un comodín: `step*.recode.vcf` significa "todos los archivos que empiezan con `step` y terminan en `.recode.vcf`", así que el comando se copia tal cual, sin reemplazar nada. No comprimas `Orestias_div.recode.vcf` ni `Orestias_maf.recode.vcf`: los usan las guías 03 y 04.
