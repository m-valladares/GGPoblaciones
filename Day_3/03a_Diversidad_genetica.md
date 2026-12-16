# 03. Diversidad genética

Usaremos el archivo **sin MAF ni LD pruning** (`Orestias_div.recode.vcf`) para la heterocigosidad, y el VCF con todos los sitios (`Orestias_allsites_filtered.vcf.gz`) para π.

### Los dos VCF de esta guía

| | `Orestias_div.recode.vcf` | `Orestias_allsites_filtered.vcf.gz` |
|---|---|---|
| **Qué contiene** | Solo sitios variables (SNPs) | Sitios variables **e invariantes** (~3,27 millones) |
| **Quién lo generó** | Tú, en la guía 02 | El equipo docente, antes del curso (ver abajo) |
| **Para qué lo usamos** | H<sub>o</sub>, H<sub>e</sub> y F<sub>IS</sub> | π por sitio con pixy (y d<sub>XY</sub> en la guía 04) |

**¿De dónde sale el VCF con todos los sitios?** Sale del **mismo llamado de genotipos** que el VCF de variantes que usaste en las guías 01 y 02: los mismos 60 peces, las mismas lecturas y el mismo genoma de referencia. La diferencia es que en el llamado se pidió a `bcftools call` que guardara **todas** las posiciones con lecturas, no solo las variables (es decir, sin la opción `-v`). El VCF de variantes de la guía 01 es simplemente ese mismo archivo, quedándose solo con las filas que tienen algo en `ALT`.

No lo generas tú porque el llamado de genotipos sobre todos los sitios necesita los archivos de lecturas mapeadas (BAM) de los 60 peces y tarda unos 20 minutos con 8 núcleos. El equipo docente lo preparó antes del curso.

**¿Qué filtros se le aplicaron?** Los mismos umbrales que elegiste en las guías 01 y 02, con algunas diferencias. Las dos últimas columnas no son dos análisis distintos: son los dos tipos de filas del **mismo archivo**, y pixy los usa juntos. Las filas con SNP aportan las diferencias entre secuencias (el numerador de π) y las filas invariantes, solo comparaciones (el denominador).

| Filtro | `Orestias_div` (guía 02) | `Orestias_allsites`: filas con SNP | `Orestias_allsites`: filas invariantes |
|---|---|---|---|
| Solo SNPs bialélicos (sin indels) | Sí | Sí | Sin indels |
| QUAL ≥ 30 | Sí | Sí | **No aplica** |
| `--minDP 3` (profundidad por genotipo) | Sí | Sí | Sí |
| `--max-missing 0.5` (datos faltantes por sitio) | Sí | Sí | Sí |
| Datos faltantes por población ≤ 50% (paso 5) | Sí | **No** | **No** |
| `--max-meanDP 43` (profundidad máxima) | Sí | Sí | Sí |
| MAF | No | No | No |
| LD pruning | No | No | No |

Las dos diferencias tienen una razón:

- **QUAL no se aplica a los invariantes** porque mide la confianza en que **hay una variante** en el sitio. En un sitio invariante, por definición, no la hay, así que su QUAL es bajo o no existe, aunque el sitio esté perfectamente secuenciado. Si filtráramos por QUAL, eliminaríamos casi todos los invariantes.
- **No se aplicó el filtro de datos faltantes por población** porque pixy ya maneja los datos faltantes por su cuenta: en cada sitio cuenta cuántos pares de secuencias de cada población se pueden comparar y divide solo por esos pares. Un sitio con pocos datos en una población aporta poco a esa población, sin sesgar su π.

Por estas diferencias, el número de SNPs no coincide exactamente entre los dos archivos: `Orestias_div` tiene 21.682 SNPs y el VCF con todos los sitios, ~22.465.

Calcularemos:

**- Heterocigosidad (H<sub>o</sub> y H<sub>e</sub>):** la base de la variación genética dentro de los individuos y las poblaciones.

**- F<sub>IS</sub> (coeficiente de endogamia):** si hay exceso o déficit de heterocigotos respecto de lo esperado bajo equilibrio de Hardy-Weinberg (clave en peces de cuencas aisladas).

**- π (diversidad nucleotídica):** el promedio de diferencias por sitio entre dos secuencias tomadas al azar.

`vcftools` necesita saber qué individuos pertenecen a qué población. Para eso tenemos los archivos `Ascotan.txt`, `Carcote.txt`, `Chungara.txt` y `Lauca.txt`.

---

## Hipótesis (antes de calcular)

Estos peces viven en sistemas acuáticos con historias geológicas muy distintas:

- **Ambientes grandes (Chungará / Lauca):** sistemas más estables que podrían haber mantenido poblaciones grandes durante mucho tiempo.
- **Salares / vertientes (Ascotán / Carcote):** si un salar se secó casi por completo en el pasado y luego se recuperó, los peces actuales descenderían de unos pocos sobrevivientes (cuello de botella).

> **Para pensar (escribe tu predicción):**
> - ¿En qué poblaciones esperas mayor H<sub>o</sub> y π? ______
> - ¿En qué poblaciones esperas un F<sub>IS</sub> positivo? ______

<details>
<summary><b>Respuesta (revísala después de correr el script 03b)</b></summary>

No hay una respuesta "correcta": lo importante es comparar tu predicción con lo que sale. En la prueba del taller:

- **π (pixy):** Ascotán > Lauca > Chungará > Carcote.
- **La hipótesis de los ambientes se cumple solo en parte.** Carcote, un salar, es la menos diversa, como esperaría la hipótesis de un cuello de botella. Pero Ascotán, también un salar, es la **más** diversa, y Chungará, un lago grande, tiene menos diversidad que Lauca. El tipo de ambiente actual no basta para predecir la diversidad: importa la historia demográfica de cada especie (tamaño poblacional a largo plazo, cuellos de botella, origen de la población), que puede ser muy distinta incluso entre especies hermanas.
- **F<sub>IS</sub>:** ninguna especie tiene un F<sub>IS</sub> relevante (todos muy cercanos a 0). No hay señal de endogamia en ninguna.
- **H<sub>o</sub>** ordena las especies de otra forma (Chungará > Carcote > Ascotán > Lauca); la pregunta 6 de la discusión explica por qué no hay que usarla para comparar diversidad entre especies.

</details>

---

## 1. Heterocigosidad y F<sub>IS</sub>

### 1a. Por población (el cálculo correcto)

VCFtools estima la homocigosidad esperada de cada individuo a partir de las frecuencias alélicas **de los individuos incluidos en el análisis**. Para que el resultado sea un F<sub>IS</sub> (endogamia **dentro** de una población), hay que correrlo por separado para cada población:

```bash
for POP in Ascotan Carcote Chungara Lauca; do
  vcftools --vcf Orestias_div.recode.vcf --keep ${POP}.txt --het --out het_${POP}
done
```

### 1b. Con todas las poblaciones juntas (para comparar)

```bash
vcftools --vcf Orestias_div.recode.vcf --het --out het_global
```

> **Para pensar:** en el cálculo global, las frecuencias alélicas "esperadas" son las del conjunto de los 4 sistemas. Si Ascotán y Carcote están casi fijados para alelos distintos, ¿qué va a pasar con la heterocigosidad esperada del conjunto en comparación con la observada en cada pez? (Pista: busca **efecto Wahlund**.)

<details>
<summary><b>Respuesta</b></summary>

La heterocigosidad **esperada** del conjunto sube, mientras que la **observada** de cada pez no cambia (su genotipo es el mismo).

Por ejemplo, si en un SNP Ascotán tiene casi solo el alelo A y Carcote casi solo el alelo G, dentro de cada especie se esperan muy pocos heterocigotos. Pero al juntar las especies, la frecuencia de cada alelo en el conjunto es cercana a 0,5, y bajo Hardy-Weinberg se esperaría que la mitad de los peces fueran heterocigotos. Como en realidad casi ninguno lo es, aparece un **déficit de heterocigotos** y F sale muy positivo.

Eso es el **efecto Wahlund**: un déficit de heterocigotos causado por juntar poblaciones con frecuencias alélicas distintas, no por endogamia. En estos datos, el F global va de 0,41 a 0,72, mientras que el F<sub>IS</sub> de cada especie está cerca de 0.

</details>

### 1c. ¿Cuántos SNPs varían dentro de cada especie?

Los 21.682 SNPs de `Orestias_div` son variables **en el conjunto de los 60 peces**, pero muchos no varían dentro de cada especie. Cuenta cuántos son polimórficos en cada una:

```bash
for POP in Ascotan Carcote Chungara Lauca; do
  n=$(bcftools view -S ${POP}.txt --force-samples Orestias_div.recode.vcf 2> /dev/null \
      | bcftools view -H -i 'INFO/AC>0 && INFO/AC<INFO/AN' | wc -l)
  echo -e "${POP}\t${n}"
done

# bcftools view -S: se queda solo con los peces de esa especie y recalcula AC y AN para ellos
# -i 'INFO/AC>0 && INFO/AC<INFO/AN': sitios donde los dos alelos están presentes en esa especie
```

Divide cada número por 21.682 para obtener la **proporción de SNPs polimórficos** de cada especie. Anótalos: los necesitarás para interpretar la H<sub>o</sub> (pregunta 6 de la discusión).

### ¿Qué entrega VCFtools?

El archivo `.het` tiene una fila por individuo con:

| Columna | Significado |
|---------|-------------|
| `O(HOM)` | Número de sitios homocigotos observados |
| `E(HOM)` | Número de sitios homocigotos esperados bajo HWE |
| `N_SITES` | Número de sitios con genotipo en ese individuo |
| `F` | Coeficiente de endogamia: (O − E) / (N − E) |

En R calcularemos H<sub>o</sub> = (N_SITES − O(HOM)) / N_SITES y H<sub>e</sub> = (N_SITES − E(HOM)) / N_SITES.

---

## 2. Diversidad nucleotídica (π)

### π (Pi), o diversidad nucleotídica

Es uno de los estadísticos más importantes en genética de poblaciones. Si la heterocigosidad nos dice qué tan variables son los individuos, π nos dice qué tan variable es la población completa a nivel de ADN.

#### 1. ¿Qué es π exactamente?
Imagina que tomas dos secuencias de ADN al azar de la misma población (por ejemplo, de dos peces de Ascotán) y las comparas base por base.
π es la proporción de sitios en que esas dos secuencias difieren, promediada entre todas las parejas posibles:

$$\pi = \frac{\text{número de diferencias entre pares de secuencias}}{\text{número de pares de secuencias comparados, sumado sobre todos los sitios}}$$

#### 2. ¿Cómo se interpreta?
- **π alto:** población grande y estable, que ha tenido tiempo de acumular y mantener variación.
- **π bajo:** población que probablemente pasó por un cuello de botella o que proviene de una colonización reciente por pocos individuos (efecto fundador).

#### 3. El problema: el denominador

π es una proporción **por sitio**. Para calcularla, el denominador tiene que incluir **todos los sitios secuenciados**: los variables y también los invariantes (que son la gran mayoría del genoma).

Nuestro `Orestias_div.recode.vcf` **solo contiene sitios variables**. Si calculamos π solo con esos sitios, el denominador queda chico y π queda muy inflado. Además, los datos faltantes complican el cálculo: si en un sitio solo 10 de los 15 peces tienen genotipo, hay menos pares de secuencias para comparar en ese sitio, y eso tiene que entrar en la cuenta.

Para hacerlo bien usaremos:

- **El VCF *all-sites*** (`Orestias_allsites_filtered.vcf.gz`), con los sitios variables **y los invariantes** de cada locus RAD (cómo se generó y filtró está al inicio de esta guía).
- **pixy** (Korunes & Samuk 2021, *Molecular Ecology Resources*), que cuenta las diferencias y los pares comparados sitio por sitio, considerando los datos faltantes.

> **Un error común que verás en la literatura.** Muchos trabajos con RAD-seq calculan π con `vcftools --site-pi` o `--window-pi` sobre un VCF que **solo tiene SNPs**. Las diferencias entre secuencias son las mismas, pero se dividen por el número de SNPs en vez de por todos los sitios secuenciados, así que π sale **cientos de veces más alto**. Ese valor no es diversidad nucleotídica: depende de cuántos sitios invariantes se dejaron fuera, que cambia con el filtrado y el método de secuenciación, y no se puede comparar con otros estudios. Cuando leas un π, revisa siempre qué denominador se usó.

---

### π por sitio con pixy

> **Cómo está organizada esta sección.** Los pasos 1 y 2 los corres tú. El cálculo de π con pixy (paso 3) tarda alrededor de una hora, así que **lo hizo el equipo docente antes del taller** y tú solo copias los resultados desde la cuenta del curso. En el paso 4 resumes esos resultados para ver el π de cada especie.

**1. Archivo de poblaciones para pixy:** dos columnas separadas por tabulación (individuo y población), sin encabezado:

```bash
for POP in Ascotan Carcote Chungara Lauca; do
  awk -v p=${POP} 'NF {print $1"\t"p}' ${POP}.txt
done > pixy_poblaciones.txt

head pixy_poblaciones.txt
cut -f2 pixy_poblaciones.txt | sort | uniq -c
```

**2. ¿Cuántos sitios invariantes y variables hay en el VCF all-sites?**

Un sitio es polimórfico si **los dos alelos aparecen en los genotipos** de nuestros peces. No basta con mirar la columna ALT: los campos AC (copias del alelo alternativo) y AN (total de alelos) del VCF vienen del llamado original y VCFtools no los actualiza al filtrar, así que primero los recalculamos con `bcftools +fill-tags`:

```bash
# Total de sitios
bcftools view -H Orestias_allsites_filtered.vcf.gz | wc -l

# Sitios polimórficos: 0 < AC < AN (ambos alelos presentes)
bcftools +fill-tags Orestias_allsites_filtered.vcf.gz -- -t AC,AN \
  | bcftools view -H -i 'INFO/AC>0 && INFO/AC<INFO/AN' | wc -l

# Sitios con algún alelo alternativo en la columna ALT (para comparar)
bcftools view -H -v snps Orestias_allsites_filtered.vcf.gz | wc -l
```

> **Para pensar:**
> - ¿Cuántos sitios invariantes hay por cada SNP? ¿Qué le pasaría a π si los dejáramos fuera?
> - El último comando da **más** sitios que el de los polimórficos (unos 450 más). Algunos de esos sitios tienen a **todos los peces homocigotos para el alelo alternativo**: difieren del genoma de referencia, pero no entre sí. ¿Por qué cuentan como invariantes para π? ¿Qué otro motivo podría hacer que un alelo aparezca en ALT pero en ningún genotipo? (Pista: piensa en `--minDP`.)

<details>
<summary><b>Respuesta</b></summary>

**Sitios invariantes por SNP.** En la prueba del taller: 3.271.897 sitios en total y 22.466 polimórficos, es decir, 3.249.431 invariantes: unos **145 sitios invariantes por cada SNP**. Si los dejáramos fuera, el denominador de π sería ~145 veces más chico y π saldría ~145 veces más alto (ver el recuadro "Un error común" más arriba).

**Los ~445 sitios de diferencia** (22.911 con `-v snps` frente a 22.466 polimórficos) tienen dos orígenes:

1. **~388 sitios donde los 60 peces son `1/1`.** Todos difieren del genoma de referencia, pero no entre sí. π mide diferencias **entre las secuencias de la muestra**, así que estos sitios aportan 0 diferencias: para π son invariantes. Pueden deberse a que el pez usado para el genoma de referencia llevaba un alelo raro, o a errores de la secuencia de referencia.
2. **~58 sitios con un alelo en ALT que no aparece en ningún genotipo.** En el llamado original, algún pez tenía ese alelo, pero su genotipo tenía menos de 3 lecturas y `--minDP 3` lo convirtió en dato faltante (`./.`). La columna ALT no se actualiza al filtrar, así que el alelo sigue listado aunque ningún genotipo lo tenga.

</details>

**3. π con pixy: el equipo docente ya lo calculó, tú copias los resultados**

pixy revisa los 3,27 millones de sitios, uno por uno, para las cuatro especies: con los 2 núcleos de cada estudiante **tarda alrededor de una hora**. Para no perder ese tiempo en el taller, el equipo docente ya lo corrió con el mismo comando que verás abajo (calculando π y también d<sub>XY</sub>, que usaremos en la guía 04). Copia los resultados:

```bash
DATOS=/home/courses/student29/Day03/Data_15ind
mkdir -p pixy_resultados
cp ${DATOS}/pixy_resultados/orestias_pi.txt ${DATOS}/pixy_resultados/orestias_dxy.txt pixy_resultados/
ls -lh pixy_resultados/
```

Este es el comando que se usó:

```bash
pixy --stats pi dxy \
  --vcf Orestias_allsites_filtered.vcf.gz \
  --populations pixy_poblaciones.txt \
  --window_size 100000 \
  --n_cores 2 \
  --output_folder pixy_resultados \
  --output_prefix orestias

# --stats pi dxy: estadísticos a calcular (pixy también puede calcular FST)
# --window_size 100000: resume los resultados en ventanas de 100 kb de cada scaffold
# --n_cores 2: núcleos a usar (el equipo docente usó 8 para que tardara menos)
```

> **Para correrlo tú después del taller:** no lo hagas en la sesión interactiva (`srun`), porque si se corta tu conexión se pierde todo. Envíalo a la cola de SLURM con `sbatch`, que sigue corriendo aunque cierres VS Code. Desde `~/Day03/Resultados_Estudiante`:
>
> ```bash
> cat > correr_pixy.sh << 'FIN'
> #!/bin/bash
> #SBATCH -J pixy
> #SBATCH -p mi100
> #SBATCH --reservation=mi100_genom
> #SBATCH -n 1
> #SBATCH -c 2
> #SBATCH --mem=8G
> #SBATCH -t 03:00:00
> #SBATCH -o pixy_%j.out
> module load miniconda3/24.7.1-zen4-5
> eval "$(conda shell.bash hook)"
> conda activate filt_vcf
> pixy --stats pi dxy --vcf Orestias_allsites_filtered.vcf.gz \
>   --populations pixy_poblaciones.txt --window_size 100000 --n_cores 2 \
>   --output_folder pixy_mio --output_prefix orestias
> FIN
>
> sbatch correr_pixy.sh
> sacct -u $USER --format=JobID,JobName,State,Elapsed -S today   # para ver si sigue corriendo
> ```
>
> Los resultados quedan en `pixy_mio/` (para no sobrescribir los que copiaste). Compáralos con los del equipo docente: deberían ser idénticos.

El resultado es `pixy_resultados/orestias_pi.txt`, con una fila por población y ventana:

| Columna | Significado |
|---------|-------------|
| `pop` | Población |
| `chromosome`, `window_pos_1`, `window_pos_2` | Scaffold e inicio/fin de la ventana |
| `avg_pi` | π promedio de la ventana |
| `no_sites` | Número de sitios con datos en la ventana |
| `count_diffs` | Diferencias entre pares de secuencias (numerador) |
| `count_comparisons` | Pares de secuencias comparados (denominador) |
| `count_missing` | Comparaciones perdidas por datos faltantes |

**Ojo: π de toda la población NO es el promedio de `avg_pi` de las ventanas.** Las ventanas tienen números de sitios muy distintos. Lo correcto es sumar numeradores y denominadores:

$$\pi_{\text{población}} = \frac{\sum \text{diferencias}}{\sum \text{comparaciones}}$$

donde *diferencias* es la columna `count_diffs` y *comparaciones*, la columna `count_comparisons` del archivo de pixy.

Así lo calcula el script de R, y así lo harás en el paso 4.

**4. π de cada especie**

Suma las diferencias y las comparaciones de todas las ventanas de cada población, y divide una suma por la otra:

```bash
awk -F'\t' 'NR>1 && $8!="NA" {d[$1]+=$7; c[$1]+=$8} END {for (p in d) printf "%s\tpi = %.5f\n", p, d[p]/c[p]}' \
  pixy_resultados/orestias_pi.txt | sort
```

(La columna 7 es `count_diffs` y la 8, `count_comparisons`.)

Deberías obtener valores del orden de 10⁻⁴: menos de una diferencia cada 1.000 pares de bases.

---

## Descargar los resultados

Descarga estos archivos con VS Code (clic derecho → **Download...**; ver la sección 5 de `00_configuracion_cluster.md`) a la carpeta `Day03_local\datos\03_diversidad` de tu computador. Puedes seleccionar varios a la vez con **Ctrl+clic**:

- **Heterocigosidad:** `het_Ascotan.het`, `het_Carcote.het`, `het_Chungara.het`, `het_Lauca.het` y `het_global.het`
- **π con pixy:** `orestias_pi.txt`, dentro de la carpeta `pixy_resultados/` (descarga el archivo, no la carpeta)

Y `metadatos_orestias.csv` a `Day03_local/datos/` (si no lo copiaste antes).

<details>
<summary><b>Alternativa sin VS Code: descargar con la terminal (scp o rsync)</b></summary>

Úsala si VS Code no se conecta. Son dos pasos (más detalles en la sección 5 de `00_configuracion_cluster.md`).

**1. En el clúster:** junta en una sola carpeta, `descarga_03`, todo lo que hay que bajar, con la misma organización que tendrá en `Day03_local\datos`:

```bash
cd ~/Day03/Resultados_Estudiante
mkdir -p descarga_03/03_diversidad
cp het_*.het pixy_resultados/orestias_pi.txt descarga_03/03_diversidad/
cp metadatos_orestias.csv descarga_03/
ls -R descarga_03
```

**2. En tu computador** (no en el clúster): abre una terminal **dentro de tu carpeta `Day03_local`** y corre el comando de tu sistema. Cambia las dos `studentXX` por tu usuario y escribe tu contraseña cuando la pida.

*Windows (PowerShell):*

```powershell
mkdir -Force datos
scp -P 4603 -r "studentXX@leftraru1.nlhpc.cl:/home/courses/studentXX/Day03/Resultados_Estudiante/descarga_03/*" datos\
```

*Mac, Linux o WSL:*

```bash
mkdir -p datos
rsync -av -e "ssh -p 4603" studentXX@leftraru1.nlhpc.cl:/home/courses/studentXX/Day03/Resultados_Estudiante/descarga_03/ datos/
```

Al terminar, revisa que los archivos estén en `Day03_local\datos\03_diversidad`.

</details>

Ahora, en RStudio, corre `03b_Diversidad_Genetica_Orestias.R`. Obtendrás los gráficos de H<sub>o</sub>, F<sub>IS</sub> (por población y global) y π con pixy, más una tabla resumen.

**¿Qué hace el script?** Las figuras quedan en `figuras/03_diversidad/`:

| Sección | Qué calcula o grafica | Figura o archivo |
|---|---|---|
| 1. Heterocigosidad | H<sub>o</sub> y H<sub>e</sub> de cada pez a partir de los `.het` de cada población, y el F de VCFtools (calculado dentro de cada población, es un F<sub>IS</sub>) | `01_Heterocigosidad_Ho.png` |
| | Compara el F de cada pez calculado dentro de su población con el calculado con los 60 peces juntos (efecto Wahlund) | `02_Endogamia_FIS_vs_global.png` |
| 2. π con pixy | π por sitio de cada población: suma de diferencias / suma de comparaciones en todos los sitios, incluidos los invariantes | `03_Pi_por_sitio_pixy.png` |
| | Variación de π entre ventanas de 100 kb (solo ventanas con ≥ 500 sitios) | `04_Pi_ventanas_pixy.png` |
| 3. Tabla | Junta todas las medidas por población | `Tabla_Diversidad_Orestias.csv` |

La consola también muestra la tabla resumen.

---

## Discusión (después de correr el script)

1. Compara el F por individuo calculado **por población** con el calculado **globalmente**. ¿Cuál de los dos es un F<sub>IS</sub>? ¿Qué parte de la diferencia se debe a la estructura entre poblaciones?
2. ¿Se cumplieron tus predicciones sobre qué poblaciones tienen mayor H<sub>o</sub> y π?
3. Si alguna población tiene F<sub>IS</sub> positivo, ¿qué explicaciones biológicas y técnicas se te ocurren? (Piensa en endogamia, en subestructura dentro de la localidad y en genotipos mal llamados por baja profundidad.)
4. Si hubieras calculado π solo con los SNPs (dividiendo por el número de SNPs en vez de por todos los sitios), ¿cuántas veces más alto te habría salido, aproximadamente? (Pista: usa los conteos del paso 2 de la sección de pixy.) ¿Por qué ese valor no se debe reportar como "diversidad nucleotídica"?
5. ¿Varía mucho π entre ventanas? ¿Qué procesos podrían generar ventanas con π muy bajo o muy alto?
6. Ordena las poblaciones de mayor a menor según H<sub>o</sub> y según π (pixy). ¿Coinciden? Si no, ¿cuál de los dos refleja mejor la diversidad genética de cada especie? (Pista: usa la proporción de SNPs polimórficos de cada especie que calculaste en la sección 1c.)
7. El genoma de referencia es de *O. ascotanensis* (Ascotán). ¿Podría eso sesgar los resultados? ¿Esperarías encontrar más SNPs en Ascotán por ser la especie de la referencia? ¿Cómo lo revisarías con tus datos?

<details>
<summary><b>Respuesta (pregunta 1)</b></summary>

El F calculado **por población** es el F<sub>IS</sub>: mide el déficit (o exceso) de heterocigotos respecto de lo esperado con las frecuencias alélicas de **la propia población** del pez. El F **global** usa las frecuencias del conjunto de las cuatro especies, así que mezcla dos cosas: la endogamia dentro de cada población y la diferenciación entre poblaciones. Se relacionan así: (1 − F<sub>IT</sub>) = (1 − F<sub>IS</sub>)(1 − F<sub>ST</sub>), donde el F global se parece a F<sub>IT</sub>.

En estos datos, el F<sub>IS</sub> promedio es prácticamente 0 en las cuatro especies, mientras que el F global es mucho más alto: **casi toda la diferencia se debe a la estructura entre especies** (efecto Wahlund), no a endogamia.

</details>

<details>
<summary><b>Respuesta (pregunta 2)</b></summary>

Depende de lo que hayas predicho; compáralo con la respuesta de la sección "Hipótesis". En la prueba del taller, π ordena Ascotán > Lauca > Chungará > Carcote, y H<sub>o</sub>, Chungará > Carcote > Ascotán > Lauca. Si tu predicción coincidió con una medida y no con la otra, revisa la pregunta 6: para comparar diversidad entre especies, la medida que vale es π con pixy.

</details>

<details>
<summary><b>Respuesta (pregunta 3)</b></summary>

En estos datos ninguna especie tiene un F<sub>IS</sub> relevante (todos muy cercanos a 0). Pero si apareciera uno positivo, las explicaciones posibles son:

**Biológicas:**
- **Endogamia:** cruzamiento entre parientes, más probable en poblaciones pequeñas y aisladas.
- **Subestructura dentro de la localidad (efecto Wahlund a pequeña escala):** si los 15 peces de una especie vienen de vertientes o sectores del salar que no se cruzan entre sí, juntarlos produce un déficit de heterocigotos, igual que al juntar especies, pero más leve.

**Técnicas:**
- **Baja profundidad:** con pocas lecturas, un heterocigoto puede leerse como homocigoto porque solo se secuenció uno de sus alelos.
- **Pérdida de alelos (*allele dropout*):** una mutación en el sitio de corte de SbfI impide que se secuencie ese alelo, y el pez parece homocigoto.
- **Datos faltantes:** los peces con muchos datos faltantes suelen tener F más alto. Puedes revisarlo en el gráfico `6_F_vs_missing.png` de la guía 01.

Para distinguir entre ellas: si el F<sub>IS</sub> positivo se asocia con la profundidad o con los datos faltantes de cada pez, lo más probable es que sea técnico.

</details>

<details>
<summary><b>Nota (pregunta 3): ¿por qué no probamos si H<sub>o</sub> y H<sub>e</sub> son significativamente distintas, como con microsatélites?</b></summary>

Con microsatélites era habitual reportar H<sub>o</sub> y H<sub>e</sub> por población y probar si F<sub>IS</sub> difiere de 0 (por ejemplo, con permutaciones en GENEPOP o FSTAT). Con miles de SNPs de RAD-seq eso cambia, por cuatro razones:

1. **Con miles de loci, casi todo sale "significativo".** Con 10–20 microsatélites, la prueba responde algo útil: con tan pocos loci, ¿el déficit de heterocigotos es real? Con ~21.000 SNPs el intervalo de confianza de F<sub>IS</sub> es tan estrecho que incluso un F<sub>IS</sub> de 0,01, biológicamente irrelevante, puede resultar significativo. Con SNPs importa más **el tamaño del efecto** que el valor p. Aquí F<sub>IS</sub> es muy cercano a 0 en las cuatro especies: valores despreciables, con o sin asterisco.
2. **La prueba de Hardy-Weinberg locus por locus se usa como filtro, no como resultado.** Cada SNP bialélico tiene poca información, así que la prueba de cada locus tiene poco poder. Además, con miles de pruebas hay que corregir por comparaciones múltiples. En la práctica, los SNPs con desvíos fuertes se usan para **detectar errores**: exceso de heterocigotos (parálogos) o déficit (pérdida de alelos).
3. **En RAD-seq, un F<sub>IS</sub> positivo muchas veces es técnico.** Con baja profundidad, un heterocigoto puede leerse como homocigoto porque solo se secuenció uno de sus alelos. La pérdida de alelos por mutaciones en el sitio de corte de la enzima también produce falsos homocigotos. Las dos cosas inflan F<sub>IS</sub>, así que un F<sub>IS</sub> "significativo" podría ser un artefacto.
4. **Lo que hace esta guía es casi lo mismo, de forma visual.** F<sub>IS</sub> es la comparación entre H<sub>o</sub> y H<sub>e</sub>: F<sub>IS</sub> = (H<sub>e</sub> − H<sub>o</sub>) / H<sub>e</sub>. La tabla resumen trae H<sub>o</sub>, H<sub>e</sub> y F<sub>IS</sub> por especie, y el gráfico `02_Endogamia_FIS_vs_global.png` muestra el F de cada pez alrededor de 0: la distribución completa, no solo un promedio con asterisco.

**Ojo con una diferencia:** VCFtools calcula un F **por individuo**, que no es lo mismo que el F<sub>IS</sub> poblacional de Weir y Cockerham que entregan GENEPOP o hierfstat. El promedio de los F individuales se le parece, pero no es idéntico.

**Para un paper**, lo estándar con SNPs es reportar el F<sub>IS</sub> poblacional con un **intervalo de confianza al 95% por bootstrap sobre loci** (por ejemplo, con la función `boot.ppfis()` del paquete de R hierfstat). Si el intervalo incluye el 0, no hay evidencia de endogamia.

</details>

<details>
<summary><b>Respuesta (pregunta 4)</b></summary>

Unas **145 veces**: hay ~3,27 millones de sitios y ~22.466 polimórficos (3.271.897 / 22.466 ≈ 145). Las diferencias entre secuencias están todas en los sitios polimórficos, así que el numerador es el mismo; solo cambia el denominador.

No se debe reportar como diversidad nucleotídica porque:
- π se define **por sitio** (diferencias por nucleótido), y ese valor no lo es.
- Depende de cuántos sitios invariantes se dejaron fuera, que cambia con los filtros, el número de individuos y el método de secuenciación. Otro laboratorio, con los mismos peces y otros filtros, obtendría otro valor.
- No se puede comparar con otros estudios ni usar para estimar θ = 4N<sub>e</sub>μ (y, con una tasa de mutación, el tamaño efectivo).

</details>

<details>
<summary><b>Respuesta (pregunta 5)</b></summary>

Sí, varía mucho. La mayoría de las ventanas tiene π cercano a 0 y unas pocas tienen valores mucho más altos. Por eso el π de la población (rombo blanco) queda por encima de la mediana: lo suben unas pocas ventanas muy diversas. En Carcote y Chungará la mediana está casi en 0.

Procesos que generan esa variación:
- **El azar de la genealogía:** cada región del genoma tiene su propia historia de coalescencia, así que π varía entre regiones aunque no actúe ninguna fuerza selectiva.
- **π muy bajo:** regiones con poca recombinación, selección de fondo (eliminación de mutaciones dañinas que arrastra la variación vecina) o barridos selectivos.
- **π muy alto:** selección balanceadora (que mantiene varios alelos por mucho tiempo), o errores técnicos: parálogos colapsados en una sola región o errores del ensamblaje.
- **Muestreo de RAD:** cada ventana de 100 kb tiene solo algunos loci RAD, así que su π es poco preciso. Una ventana extrema puede serlo solo por azar.

</details>

<details>
<summary><b>Respuesta (pregunta 6)</b></summary>

No coinciden:

| | 1° | 2° | 3° | 4° |
|---|---|---|---|---|
| H<sub>o</sub> | Chungará | Carcote | Ascotán | Lauca |
| π (pixy) | Ascotán | Lauca | Chungará | Carcote |

**π refleja mejor la diversidad de cada especie.** VCFtools calcula H<sub>o</sub> solo sobre los SNPs que son polimórficos **dentro de los peces analizados**, y ese número cambia mucho entre especies (sección 1c): Ascotán tiene más del doble de SNPs polimórficos que Carcote. H<sub>o</sub> responde "en los sitios que varían en esta especie, ¿qué tan heterocigotos son sus peces?", no "¿cuánta diversidad tiene la especie?". Es el mismo problema del denominador que con π.

Si corriges H<sub>o</sub> multiplicándola por la proporción de SNPs polimórficos, recuperas el orden de pixy: Ascotán > Lauca > Chungará > Carcote.

**Mensaje:** H<sub>o</sub> y F<sub>IS</sub> de VCFtools sirven para mirar **dentro** de una población (endogamia, individuos raros), no para comparar la diversidad **entre** poblaciones. Para eso, π por sitio.

</details>

<details>
<summary><b>Respuesta (pregunta 7)</b></summary>

**No esperarías más SNPs en Ascotán.** Un SNP es una posición donde **los peces de la muestra difieren entre sí**, no una diferencia con la referencia. Un sitio donde todos los peces difieren del genoma de referencia no es un SNP en nuestros datos: es un sitio invariante para π (como los ~388 sitios donde los 60 peces son `1/1`, que viste al contar los sitios del VCF all-sites). La referencia define las coordenadas, no qué es polimórfico.

**Pero sí puede haber sesgo de referencia (o de mapeo)**, por otra vía:

1. **Las lecturas de especies más lejanas mapean peor.** Una lectura de Lauca tiene más diferencias con el genoma de Ascotán que una de Ascotán; si acumula muchas, el mapeador le da baja calidad de mapeo (y se descarta con `-q 20`) o no la mapea. Eso genera **más datos faltantes** en las especies lejanas.
2. **Se pierden justo los loci más variables.** Los loci que no mapean son los que acumulan más diferencias, así que la diversidad (π) de las especies lejanas y su divergencia con Ascotán (d<sub>XY</sub>, F<sub>ST</sub>) podrían quedar **subestimadas**.
3. **Dentro de cada pez, el alelo de la referencia mapea un poco mejor**, lo que puede producir desbalance hacia el alelo `REF` y algunos heterocigotos leídos como homocigotos.

**¿Se ve en estos datos? Todo indica que el sesgo es pequeño:**

- **Datos faltantes:** los peces de Ascotán no tienen menos datos faltantes que los demás (gráfico `6_F_vs_missing.png` de la guía 01). Con un sesgo fuerte, Ascotán tendría claramente menos.
- **El orden de π no sigue la distancia a la referencia:** si el sesgo dominara, Carcote (la especie hermana de Ascotán) debería ser la segunda más diversa y las del Parque Nacional Lauca (Lauca y Chungará), las menos. En cambio, Carcote es la **menos** diversa y Lauca la segunda **más** diversa. El orden refleja la biología de cada especie, no su parentesco con la referencia.
- **Las especies son cercanas:** d<sub>XY</sub> entre especies es de menos de una diferencia cada 500 pb. Una lectura de 100 pb de Lauca tiene, en promedio, menos de una diferencia con la referencia: muy lejos de lo que haría fallar el mapeo.

**Cómo revisarlo directamente:** cuenta, en el resultado de pixy, cuántos sitios y pares de secuencias se analizaron en cada población. Desde `~/Day03/Resultados_Estudiante`:

```bash
awk -F'\t' 'NR>1 && $8!="NA" {n[$1]+=$6; c[$1]+=$8} END {for (p in n) print p, n[p], c[p]}' pixy_resultados/orestias_pi.txt
```

La segunda columna es el número de sitios y la tercera, los pares comparados. Si Ascotán tuviera claramente más sitios o comparaciones que las otras especies, sería una señal de sesgo de referencia.

En la prueba del taller, Ascotán tuvo algunos sitios más, pero la diferencia fue **menor al 1%** y no sigue la distancia a la referencia: la que tiene menos sitios es **Carcote, la especie hermana de Ascotán**, no una del Parque Nacional Lauca. Con un sesgo de referencia importante, esperaríamos lo contrario. Conclusión: en estos datos el sesgo de referencia es despreciable y no explica las diferencias de π entre especies.

</details>

---


