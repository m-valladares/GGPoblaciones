# 05. Demostración: ¿cuánto dependen los resultados del filtrado?

En la guía 02 dijimos que **no hay un "botón mágico" de filtrado**. Para comprobarlo, el equipo docente repitió el análisis cambiando **un filtro a la vez** y comparó cuántos SNPs quedan, la heterocigosidad, F<sub>IS</sub>, F<sub>ST</sub> y el PCA. Tú no necesitas correr nada: las figuras y los resultados se muestran en clase; responde las preguntas y lo discutimos en conjunto.

---

## Qué se comparó

Todos los escenarios parten del mismo VCF (60 peces) y comparten estos filtros: SNPs bialélicos, QUAL ≥ 30, genotipo en al menos el 50% de los peces (`--max-missing 0.5`), como máximo 50% de datos faltantes en cada población (paso 5 de la guía 02) y profundidad media máxima de 43x (`--max-meanDP 43`).

Lo que cambia es la **profundidad mínima por genotipo** (`--minDP`) o la **frecuencia mínima del alelo menor** (`--maf`):

| Escenario | `--minDP` | `--maf` | Qué se prueba |
|---|---|---|---|
| minDP1_maf0.05 | 1 (sin filtro) | 0.05 | ¿Qué pasa si aceptamos genotipos con 1 o 2 lecturas? |
| **minDP3_maf0.05** | **3** | **0.05** | **Referencia (los filtros de la guía 02)** |
| minDP5_maf0.05 | 5 | 0.05 | ¿Y si somos más exigentes con la profundidad? |
| minDP3_maf0 | 3 | 0 (sin filtro) | ¿Qué pasa si incluimos las variantes más raras? |
| minDP3_maf0.01 | 3 | 0.01 | MAF permisivo |
| minDP3_maf0.10 | 3 | 0.10 | MAF estricto |

> **¿Por qué no comparamos `--max-missing`?** En la guía 01 viste que los datos faltantes por sitio tienen una distribución **bimodal**: casi todos los sitios tienen más de 95% de datos faltantes (sitios huérfanos) o casi 0%, y prácticamente no hay sitios en el medio. Por eso, usar `--max-missing` 0,3, 0,5 o 0,7 deja casi los mismos sitios: en estos datos ese filtro es robusto.

---

## 1. ¿Cuántos SNPs quedan?

> *La figura de esta sección se muestra en clase.*

**Tabla 1.** Resumen por escenario. *SNPs diversidad*: set sin MAF (guías 03); *SNPs estructura*: set con MAF (guía 04).

| Escenario | --minDP | --maf | SNPs diversidad | SNPs estructura | SNPs tras pruning |
|---|---|---|---|---|---|
| minDP1_maf0.05 | 1 | 0.05 | 22.015 | 11.972 |  7.045 |
| minDP3_maf0.05 (referencia) | 3 | 0.05 | 21.682 | 11.723 |  6.939 |
| minDP5_maf0.05 | 5 | 0.05 | 21.455 | 11.542 |  6.869 |
| minDP3_maf0 | 3 | 0 | 21.682 | 21.682 | 15.384 |
| minDP3_maf0.01 | 3 | 0.01 | 21.682 | 15.282 |  9.751 |
| minDP3_maf0.10 | 3 | 0.1 | 21.682 |  9.182 |  5.185 |

> **Para pensar:**
> - ¿Qué filtro elimina más SNPs: subir `--minDP` de 3 a 5, o subir `--maf` de 0,05 a 0,10?
> - ¿Por qué `--minDP` cambia el set de diversidad y `--maf` no? (Pista: ¿en qué paso de la guía 02 se aplica cada filtro?)
> - El LD pruning elimina una gran parte de los SNPs en todos los escenarios. ¿Cambia mucho el número de SNPs tras el pruning entre escenarios?

<details>
<summary><b>Respuesta</b></summary>

- **El MAF elimina muchos más SNPs.** Subir `--minDP` de 3 a 5 quita 227 SNPs del set de diversidad (21.682 → 21.455) y 181 del de estructura (11.723 → 11.542), cerca de un 1%. Subir `--maf` de 0,05 a 0,10 quita 2.541 SNPs del set de estructura (11.723 → 9.182), un 22%.
- **`--minDP` se aplica en el paso 2 de la guía 02**, antes del filtro de datos faltantes: al convertir genotipos en faltantes, cambia qué sitios pasan los pasos 3 y 5, y por eso cambia el set de diversidad. **`--maf` se aplica en el paso 7**, después de que ya se creó el set de diversidad (`Orestias_div`), así que solo afecta al set de estructura.
- **Sí cambia mucho en números absolutos** (de 5.185 a 15.384 SNPs), sobre todo con el MAF. En proporción, el pruning conserva entre 56% y 71% de los SNPs; conserva más cuando no hay filtro de MAF. Un SNP raro casi no puede tener r² alto con un SNP común (sus frecuencias son muy distintas), así que los SNPs raros tienden a sobrevivir al pruning.

</details>

---

## 2. Profundidad mínima por genotipo: efecto en H<sub>o</sub> y F<sub>IS</sub>

> *La figura de esta sección se muestra en clase.*

La figura compara H<sub>o</sub> y F<sub>IS</sub> promedio de los individuos de cada población (set de diversidad, sin filtro de MAF) con `--minDP` 1, 3 y 5.

Con pocas lecturas, un heterocigoto puede llamarse como homocigoto si solo se leyó uno de sus dos alelos. Por eso, en teoría, aceptar genotipos con 1 o 2 lecturas (`--minDP 1`) debería dar **menos heterocigotos (H<sub>o</sub> más baja) y un F<sub>IS</sub> más alto**, sin que haya endogamia real.

En estos datos, sin embargo, H<sub>o</sub> y F<sub>IS</sub> cambian solo en el tercer decimal, y no siempre en la dirección esperada.

> **Para pensar:**
> - ¿Por qué el filtro casi no tiene efecto aquí? (Pista: en la guía 01, ¿cuál era la profundidad típica de los genotipos en los sitios compartidos? ¿Cuántos genotipos tendrán menos de 3 lecturas?)
> - Con pocas lecturas también pueden aparecer **heterocigotos falsos** (un error de secuenciación que parece un segundo alelo). ¿Cómo podrían compensarse ambos errores?
> - ¿En qué tipo de datos esperarías que `--minDP` sí cambie mucho los resultados? (Piensa en secuenciación de baja cobertura, por ejemplo 3–5x por individuo.)
> - Compara estos F<sub>IS</sub> (calculados por población) con el F de la guía 01, calculado con las cuatro poblaciones juntas. ¿Qué explica la diferencia?

<details>
<summary><b>Respuesta</b></summary>

- **Porque la profundidad es alta.** En los sitios compartidos cada pez tiene ~30x en promedio (guía 01), así que muy pocos genotipos tienen menos de 3 lecturas: el filtro casi no tiene genotipos que eliminar.
- **Dos errores opuestos.** Con pocas lecturas, un heterocigoto puede leerse como homocigoto (baja H<sub>o</sub>), pero un error de secuenciación también puede parecer un segundo alelo y crear un heterocigoto falso (sube H<sub>o</sub>). Si ocurren con frecuencia parecida, se compensan. Carcote es un ejemplo: con `--minDP 1` su H<sub>o</sub> sube un poco y su F<sub>IS</sub> baja, lo contrario de lo esperado en teoría. Ahí parecen dominar los heterocigotos falsos.
- **En datos de baja cobertura** (por ejemplo 3–5x por individuo, como en algunos diseños de muchos individuos con poca secuenciación), una gran parte de los genotipos tendría 1 o 2 lecturas, y este filtro sí cambiaría mucho H<sub>o</sub> y F<sub>IS</sub>. Por eso el umbral se decide después del diagnóstico de la guía 01.
- **Es el efecto Wahlund.** Al juntar las cuatro especies, las frecuencias alélicas "globales" predicen más heterocigotos de los que hay, porque cada especie tiene frecuencias distintas. El resultado es un exceso de homocigotos (F global alto) aunque dentro de cada especie el apareamiento sea aleatorio (F<sub>IS</sub> ≈ 0). No es endogamia: es estructura.

</details>

---

## 3. F<sub>ST</sub> entre pares de especies

> *La figura de esta sección se muestra en clase.*

Con `--minDP` el F<sub>ST</sub> casi no cambia. Con `--maf` sí: entre MAF 0 y MAF 0,10, el F<sub>ST</sub> de los dos pares sube.

> **Para pensar:**
> - Mira la razón F<sub>ST</sub> antiguo / F<sub>ST</sub> reciente en cada escenario. ¿Cuánto varía?
> - ¿Cambia el valor de F<sub>ST</sub> según el MAF? ¿En qué dirección? (Piensa en qué aportan los alelos raros a la diferencia entre especies.)
> - ¿Cambia la **conclusión** principal: el par antiguo (Ascotán–Carcote) más diferenciado que el reciente (Lauca–Chungará)?
> - Si comparas tu F<sub>ST</sub> con el de otro estudio, ¿por qué importa saber qué MAF usaron?

<details>
<summary><b>Respuesta</b></summary>

- **La razón casi no varía:** en los seis escenarios se mantiene cerca de 3.
- **Sí: al subir el MAF, sube el F<sub>ST</sub>.** Un alelo raro tiene por fuerza baja frecuencia en todas las especies, y el F<sub>ST</sub> máximo posible de un sitio está limitado por la frecuencia de sus alelos (Jakobsson et al. 2013). Los sitios raros tienen F<sub>ST</sub> bajo y "diluyen" el promedio; al quitarlos quedan los SNPs de frecuencia intermedia, que son los que pueden mostrar grandes diferencias entre especies.
- **La conclusión no cambia:** en los seis escenarios el par antiguo está unas 3 veces más diferenciado que el reciente.
- **Porque el valor absoluto depende del MAF** (y de otros filtros): en estos mismos datos, el F<sub>ST</sub> de Ascotán–Carcote cambia cerca de 0,1 entre MAF 0 y MAF 0,10. Una diferencia de ese tamaño entre dos estudios podría deberse solo a los filtros. Solo se pueden comparar F<sub>ST</sub> calculados con los mismos criterios.

</details>

---

## 4. PCA

> *La figura de esta sección se muestra en clase.*

> **Ojo con los porcentajes:** en esta demostración el PCA se calculó con `--pca 10`, así que el % de cada panel es el % **entre los 10 primeros PCs**, no de la varianza total (ver la guía 04, sección 2). Sirve para comparar escenarios entre sí, pero no para compararlo con el % de tu PCA de la guía 04, que se calculó con todos los PCs.

> **Ojo con los ejes:** en algunos paneles Ascotán aparece arriba y Carcote abajo, y en otros al revés. El **signo** de un PC es arbitrario: invertir un eje no cambia el resultado. Lo que importa es qué grupos se separan y cuánto.

> **Para pensar:**
> - ¿Cambian los grupos que se forman en el PCA? ¿Cambian los detalles (distancias, dispersión dentro de cada grupo, % de varianza)?
> - El % de varianza del PC1 (entre los 10 PCs) aumenta al subir el MAF. ¿Por qué quitar alelos raros aumenta la varianza explicada por la separación entre especies?
> - ¿Por qué el PCA es menos sensible a estos filtros que H<sub>o</sub> o F<sub>IS</sub>?

<details>
<summary><b>Respuesta</b></summary>

- **Los grupos no cambian:** en los seis escenarios el PC1 separa las especies de salar de las del Parque Nacional Lauca, el PC2 separa Ascotán de Carcote, y Lauca y Chungará quedan casi superpuestas. Los detalles sí cambian un poco: el % de varianza, la posición exacta de cada grupo y, en algunos paneles, el signo de los ejes (que es arbitrario).
- **Los alelos raros agregan variación que no tiene que ver con las especies:** un alelo que está en uno o dos peces hace que esos peces se diferencien un poco del resto, y esa variación queda repartida entre muchos PCs. Al quitarlos, una parte mayor de la varianza que queda corresponde a las diferencias entre especies, que recoge el PC1. Recuerda que aquí son porcentajes entre los 10 primeros PCs.
- **El PCA lo dominan los SNPs comunes** con grandes diferencias de frecuencia entre especies, y esos pasan todos los filtros. Agregar o quitar SNPs raros, o cambiar algunos genotipos de baja profundidad, apenas mueve la geometría. H<sub>o</sub> y F<sub>IS</sub>, en cambio, dependen genotipo a genotipo de que cada heterocigoto esté bien llamado.

</details>

---

## Discusión final

1. ¿Qué resultados de este set de datos son **robustos** (no cambian con los filtros) y cuáles son **sensibles**?
2. Con lo que viste, ¿qué filtros reportarías en la sección de métodos de un paper y cómo los justificarías?
3. Si tuvieras que analizar tus propios datos, ¿qué comparación de este tipo harías antes de interpretar los resultados?

<details>
<summary><b>Respuesta</b></summary>

1. **Robustos:** los grupos del PCA, el orden de diferenciación (antiguo > reciente, con una razón de ~3 en todos los escenarios) y H<sub>o</sub> y F<sub>IS</sub> frente a `--minDP` en estos datos. **Sensibles:** el valor absoluto de F<sub>ST</sub>, el número de SNPs y el % de varianza del PCA, sobre todo frente al MAF. En resumen: las conclusiones **relativas** son robustas; los valores **absolutos** dependen de los filtros.
2. Todos los filtros con sus valores (QUAL ≥ 30, `--minDP 3`, `--max-missing 0.5`, missing por población ≤ 50%, `--max-meanDP 43`, MAF 0,05, LD pruning con r² 0,2 en ventanas de 50 kb) y la justificación de cada uno a partir del diagnóstico de la guía 01 (el valle de la distribución de QUAL, el percentil 95 de la profundidad, la profundidad típica de los genotipos). También qué set se usó en cada análisis (con o sin MAF, con o sin pruning) y, idealmente, un análisis de sensibilidad como este en el material suplementario.
3. Repetir los análisis principales cambiando **un filtro a la vez** alrededor de los valores elegidos, empezando por los que más pesan en tus datos (aquí, el MAF; en datos de baja cobertura, `--minDP`), y revisar si cambian las **conclusiones**, no solo los números.

</details>

---

