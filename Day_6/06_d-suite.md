# Práctico: Detección de flujo génico e introgresión con Dsuite (ABBA-BABA y *f-branch*)

En este práctico evaluaremos formalmente la presencia de **flujo génico (introgresión)** frente a la **retención de polimorfismo ancestral (ILS, *Incomplete Lineage Sorting*)** utilizando el mismo conjunto de datos de *Nothofagus* analizado en TreeMix (~5.000 SNPs bialélicos podados por desequilibrio de ligamiento).

---

## 1. Solicitar recursos en el clúster (Slurm)

Para evitar saturar el nodo de acceso cuando todos ejecuten el práctico al mismo tiempo, inicia una sesión interactiva en el nodo de cómputo:

```bash
srun -p mi100 --reservation=mi100_genom --pty --mem=2G -n 1 -c 1 --time=00:45:00 /bin/bash
```

---

## 2. Preparar el directorio de trabajo

Crea tu carpeta de trabajo y copia los archivos de entrada compartidos desde `/home/courses/student23/06d-suite`:

```bash
mkdir -p ~/06d-suite
cd ~/06d-suite

cp /home/courses/student23/06d-suite/practico_dsuite_5k.vcf .
cp /home/courses/student23/06d-suite/SETS.txt .
cp /home/courses/student23/06d-suite/arbol_5ind.nwk .
cp /home/courses/student23/06d-suite/arbol_corto.nwk .

ls -lh
```

### Archivos de entrada

| Archivo | Descripción |
| :--- | :--- |
| **`practico_dsuite_5k.vcf`** | Matriz de ~5.000 SNPs bialélicos limpios y podados por LD. Contiene las muestras en formato `FID_IID` (generado por PLINK). |
| **`SETS.txt`** | Tabla de 2 columnas separadas por tabulador: `ID_muestra_en_VCF` y `Población/Especie`. El grupo externo debe llamarse literalmente **`Outgroup`**. Las muestras que no aparecen en este archivo son ignoradas automáticamente por Dsuite. |
| **`arbol_5ind.nwk`** | Árbol guía de especies en formato Newick: `(Outgroup,(Nan_NOR,(Npu_NOR,(Nni_NOR,(Ndo_NOR,Nbe_NOR)))));`. |
| **`arbol_corto.nwk`** | Mismo árbol guía con nombres abreviados (sin `_NOR`) para mejorar la legibilidad del gráfico *f-branch*. |

Revisa el contenido de `SETS.txt`:
```bash
cat SETS.txt
```
```text
Nan_NOR_Nan_NOR         Nan_NOR
Nbe_NOR_Nbe_NOR         Nbe_NOR
Ndo_NOR_Ndo_NOR         Ndo_NOR
Nni_NOR_Nni_NOR         Nni_NOR
Npu_CHI_BT_Npu_CHI_BT   Npu_NOR
Nma_out_Nma_out         Outgroup
```

---

## 3. Ejecutar `Dsuite Dtrios` (Estadísticos $D$ y $f_4$-ratio)

Usaremos el binario compilado de **Dsuite** ubicado en `/home/courses/student23/06d-suite/Dsuite/Build/Dsuite`.

El comando `Dtrios` evalúa todos los tríos posibles de especies `(((P1, P2), P3), Outgroup)` y calcula el exceso de alelos compartidos entre `P3` y `P2` (patrón **ABBA**) frente a `P3` y `P1` (patrón **BABA**).

```bash
/home/courses/student23/06d-suite/Dsuite/Build/Dsuite Dtrios \
  -t arbol_5ind.nwk \
  -o n_dsuite_5ind \
  practico_dsuite_5k.vcf \
  SETS.txt
```

### Archivos de salida de `Dtrios`

| Archivo | Descripción |
| :--- | :--- |
| **`n_dsuite_5ind_BBAA.txt`** | Ordena cada trío de manera que el par `(P1, P2)` sea el que comparte el mayor número de sitios derivados `BBAA` (mayor similitud alélica), independientemente del árbol guía. |
| **`n_dsuite_5ind_tree.txt`** | Ordena cada trío siguiendo estrictamente la topología de **`arbol_5ind.nwk`**. Este archivo es el que se usa para calcular el *f-branch*. |
| **`n_dsuite_5ind_Dmin.txt`** | Ordena cada trío para minimizar el valor absoluto del estadístico $D$ (criterio más conservador). |

Inspecciona las tablas generadas:
```bash
cat n_dsuite_5ind_BBAA.txt
echo "---"
cat n_dsuite_5ind_tree.txt
```

---

## 4. Calcular el estadístico *f-branch* ($f_b$)

Cuando una introgresión ocurre en una rama interna o involucra especies cercanas, varios tríos en `BBAA.txt` o `tree.txt` pueden resultar significativos al mismo tiempo por **correlación filogenética**. El estadístico **$f$-branch ($f_b$)** resume esa matriz sobre el árbol guía para identificar qué rama específica comparte el exceso de alelos de manera más directa y parsimoniosa.

```bash
/home/courses/student23/06d-suite/Dsuite/Build/Dsuite Fbranch \
  arbol_5ind.nwk \
  n_dsuite_5ind_tree.txt > n_dsuite_5ind_fbranch.txt

cat n_dsuite_5ind_fbranch.txt
```

---

## 5. Graficar el *f-branch* con `dtools.py`

Para generar el mapa de calor del *f-branch* con nombres cortos legibles, creamos primero una versión abreviada de la tabla y usamos el entorno compartido de Python (`/home/courses/student23/.conda/envs/dtools_py`):

```bash
# 1. Acortar etiquetas para que no se corten en el gráfico
sed 's/_NOR//g' n_dsuite_5ind_fbranch.txt > fbranch_corto.txt

# 2. Cargar conda y ejecutar dtools.py
module load miniconda3
/home/courses/student23/.conda/envs/dtools_py/bin/python \
  /home/courses/student23/06d-suite/Dsuite/utils/dtools.py \
  fbranch_corto.txt \
  arbol_corto.nwk

# 3. Verificar los gráficos generados
ls -lh fbranch.*
```

*(Los mensajes `SyntaxWarning: invalid escape sequence` son advertencias menores de Python 3 y no afectan la generación de los archivos **`fbranch.png`** y **`fbranch.svg`**).*

---

## 6. Interpretación de los estadísticos ABBA-BABA y *f-branch*

### Columnas clave en `*_BBAA.txt` y `*_tree.txt`

* **`BBAA`**: Conteo de sitios donde `P1` y `P2` comparten el alelo derivado (`B`) y `P3`/`Outgroup` tienen el ancestral (`A`). Refleja la historia compartida del par hermano `(P1, P2)`.
* **`ABBA`**: Conteo de sitios donde `P2` y `P3` comparten el alelo derivado (`B`).
* **`BABA`**: Conteo de sitios donde `P1` y `P3` comparten el alelo derivado (`B`).
* **`Dstatistic` ($D$)**: Mide la asimetría entre `ABBA` y `BABA`:
  $$D = \frac{n(\text{ABBA}) - n(\text{BABA})}{n(\text{ABBA}) + n(\text{BABA})}$$
  * **$D \approx 0$**: Simetría entre `ABBA` y `BABA` $\rightarrow$ compatible con **ILS puro**.
  * **$D > 0$**: Exceso de alelos compartidos entre **`P2` y `P3`**.
  * **$D < 0$**: Exceso de alelos compartidos entre **`P1` y `P3`**.
* **`Z-score` y `p-value`**: Calculados por *block jackknife*. Como regla estándar en genómica de poblaciones, un **$|Z\text{-score}| > 3$** (equivalente a $p < 0.0027$) permite **rechazar formalmente el ILS** como única explicación y apoyar un evento de **flujo génico**.
* **`f4-ratio`**: Estimación aproximada de la **proporción de ascendencia** (fracción del genoma) que provino por flujo génico desde `P3`.

### Cómo leer el gráfico **`fbranch.png`**

* **Celdas blancas ($f_b \approx 0.00$):** Pares evaluables donde no hay exceso significativo de alelos compartidos (compatibles con ILS bajo el árbol guía).
* **Celdas grises (`nan`):** Comparaciones no evaluables topológicamente (por ejemplo, especies hermanas entre sí o relaciones con nodos internos donde no puede formarse un trío `(((P1, P2), P3), Outgroup)`).
* **Celdas rojas ($f_b > 0$):** Indican un exceso estadísticamente significativo de alelos compartidos entre la rama del eje vertical y la especie del eje horizontal.
  * En este set de datos, el único cuadro rojo oscuro aparece en la fila **`Nni`** y columna **`Npu`** ($f_b \approx 0.15$), resumiendo los dos tríos significativos de `n_dsuite_5ind_tree.txt`:
    * `Nbe_NOR, Nni_NOR, Npu_NOR`: $Z = 2.97$ ($p = 0.0030$), $f_4\text{-ratio} = 0.137$
    * `Ndo_NOR, Nni_NOR, Npu_NOR`: $Z = 4.24$ ($p = 2.2\times 10^{-5}$), $f_4\text{-ratio} = 0.165$

---

## 7. Comparación directa: TreeMix vs. Dsuite

| Aspecto | TreeMix ($m = 1$) | Dsuite (`Dtrios` + `Fbranch`) |
| :--- | :--- | :--- |
| **¿Qué modela?** | Un grafo de mezcla ajustado a la matriz de covarianza de frecuencias alélicas. | Pruebas formales de asimetría de alelos derivados (`ABBA` vs. `BABA`) por trío. |
| **¿Descarta ILS?** | No explícitamente; si se fuerza un $m$ bajo o inadecuado, puede colocar flechas débiles o inestables. | Sí, mediante el **$Z$-score** ($|Z| > 3$ rechaza la simetría esperada bajo ILS). |
| **Resultado en este práctico** | Sugiere una flecha débil (`weight` bajo) de `Nni_NOR` $\rightarrow$ `Nbe_NOR` y deja un residuo fuerte ($+4.1\text{ SE}$) entre `Ndo_NOR` y `Nbe_NOR`. | El trío `(Ndo_NOR, Nbe_NOR, Nni_NOR)` no es significativo ($Z = 1.28, p = 0.201$). En cambio, bajo el árbol guía, detecta una señal clara de introgresión (~15%) entre **`Nni_NOR`** y **`Npu_NOR`**. |