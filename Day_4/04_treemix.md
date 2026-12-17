# Práctico: Inferencia de Flujo Génico e Introgresión con TreeMix y OptM

> **Nota metodológica fundamental:**
>
> A diferencia de una filogenia estrictamente bifurcada, **TreeMix** modela la historia evolutiva de poblaciones o especies como un **grafo de mezcla** (*admixture graph*). A partir de las frecuencias alélicas genómicas, estima la matriz de covarianza entre taxones y añade secuencialmente eventos de migración ($m$) para explicar los residuos no resueltos por el árbol base, permitiendo distinguir divergencia con flujo génico de retención de polimorfismo ancestral (ILS).

## 1. Preparación del espacio de trabajo y recursos

### Paso 1: Crear la carpeta de trabajo

Para mantener ordenados los archivos que generaremos hoy sin modificar los datos compartidos, crea un directorio dedicado en tu propia cuenta (`studentXX`) y entra en él:

```bash
mkdir -p ~/day04/treemix
cd ~/day04/treemix
```

### Paso 2: Solicitar recursos en el clúster (Slurm)

Nunca ejecutamos análisis bioinformáticos en el nodo de inicio (`leftraru`). Primero solicitamos una sesión interactiva en un nodo de cómputo *(si ya tienes una sesión activa en un nodo de cómputo, salta este paso)*:

```bash
srun -p mi100 --reservation=mi100_genom --pty --mem=2G -n 1 -c 1 --time=00:45:00 /bin/bash
```

*(Verifica que el nombre del nodo en tu prompt cambie desde `leftraruX` al nodo asignado).*

### Paso 3: Activar el ambiente Conda compartido del práctico (`treemix`)

Para evitar saturar el almacenamiento del clúster o colapsar los nodos con instalaciones simultáneas, utilizaremos un ambiente Conda centralizado ya configurado en la cuenta del curso (`/home/courses/student23/.conda/envs/treemix`). Al activarlo por ruta absoluta, Conda carga los ejecutables (`treemix`, `Rscript` y `zip`) directamente en memoria en **modo lectura**, sin copiar archivos ni descargar paquetes en tu cuenta.

Ejecuta estos tres comandos en orden:

```bash
module load miniconda3
source $(conda info --base)/etc/profile.d/conda.sh
conda activate /home/courses/student23/.conda/envs/treemix
```

* **¿Qué deberías ver?** El prefijo `(treemix)` al inicio de tu línea de comandos.
* **Verificación opcional:** Puedes comprobar que los programas responden desde el ambiente compartido ejecutando `which treemix Rscript` (debe apuntar a `/home/courses/student23/.conda/envs/treemix/bin/...`).

> **¿Cómo se creó este ambiente? (Solo referencia — NO ejecutar en clase)**
>
> Para replicar este entorno en servidores propios en el futuro, el ambiente se construyó usando canales abiertos de Bioconda y Conda-Forge (`--override-channels`):
>
> ```bash
> conda create -n treemix --override-channels -c conda-forge -c bioconda treemix r-base zip -y
> ```
>
> *En esta sesión **no** debes correr este comando, ya que el ambiente está instalado y compartido en `/home/courses/student23/.conda/envs/treemix`.*

## 2. Origen y exploración de los archivos de entrada

Los datos preprocesados para este práctico provienen de secuenciación de genoma completo (*Whole-Genome Sequencing*) de especies sudamericanas del subgénero ***Nothofagus*** (*N. antarctica*, *N. betuloides*, *N. dombeyi*, *N. nitida* y *N. pumilio*), alojados en `/home/courses/student23/02treemix/sin_outgroup/`.

> **¿Cómo se prepararon los archivos de entrada? (Solo referencia — NO ejecutar en clase)**
>
> Dado que partir desde un archivo VCF completo con \~16.7 millones de sitios tomaría demasiado tiempo para una sesión práctica, los archivos fueron preprocesados mediante el siguiente flujo bioinformático:
>
> 1. **Filtrado de variantes con `vcftools`:** Se seleccionaron únicamente sitios bialélicos (`--min-alleles 2 --max-alleles 2`), polimórficos (`--mac 1`) y sin datos faltantes (`--max-missing 1`), obteniendo **9,735,556 SNPs** de alta calidad:
>
>    ```bash
>    vcftools --gzvcf subgenerofiltered.vcf.gz --keep muestras_practico.txt \
>      --mac 1 --min-alleles 2 --max-alleles 2 --max-missing 1 --recode --stdout | bgzip > practico_filtrado.vcf.gz
>    ```
>
> 2. **Cálculo de frecuencias alélicas estratificadas con `PLINK`:** Se calcularon las frecuencias y conteos alélicos por especie/población (`--freq --within cluster.clust`), generando la tabla estratificada `.frq.strat.gz`.
>
> 3. **Submuestreo genómico y formato TreeMix:** Se extrajeron **\~5,000 SNPs polimórficos** espaciados uniformemente a lo largo del genoma y se convirtieron al formato de conteos `referencia,alternativo` requerido por TreeMix (`practico_sin_out_5k.treemix.frq.gz`).

### Paso 1: Copiar los scripts auxiliares y explorar la tabla de frecuencias

Copia los scripts de graficación y la lista de poblaciones a tu carpeta local `~/day04/treemix`, e inspecciona las primeras líneas de la matriz de frecuencias alélicas:

```bash
cp /home/courses/student23/02treemix/sin_outgroup/plotting_funcs.R .
cp /home/courses/student23/02treemix/sin_outgroup/pop.list .

zcat /home/courses/student23/02treemix/sin_outgroup/practico_sin_out_5k.treemix.frq.gz | head -n 5
```

* **¿Qué deberías ver?**

  * La primera fila contiene los identificadores de las 5 especies del subgénero *Nothofagus*: `Nan_NOR` (*N. antarctica*), `Nbe_NOR` (*N. betuloides*), `Ndo_NOR` (*N. dombeyi*), `Nni_NOR` (*N. nitida*) y `Npu_NOR` (*N. pumilio*).

  * Cada fila siguiente representa un SNP con el conteo de alelos (`referencia,alternativo`) por taxón.

  * El archivo `pop.list` contiene los mismos 5 nombres en formato columna.

## 3. Estimación del número óptimo de eventos de migración ($m$) con OptM

Antes de interpretar un árbol con flujo génico, debemos determinar cuántos eventos de migración ($m$) están estadísticamente justificados por los datos sin sobreajustar el modelo. Para ello ejecutaremos **5 réplicas con remuestreo *bootstrap*** para cada valor de $m \in \{0, 1, 2, 3, 4\}$.

### Paso 1: Ejecutar las 25 réplicas de TreeMix

Crea una subcarpeta `optm_out/` y ejecuta el bucle de réplicas apuntando al archivo de frecuencias compartido:

```bash
mkdir -p optm_out

for m in {0..4}; do
  for rep in {1..5}; do
    treemix -i /home/courses/student23/02treemix/sin_outgroup/practico_sin_out_5k.treemix.frq.gz \
      -m ${m} \
      -o optm_out/practico_m${m}_rep${rep} \
      -root Nan_NOR \
      -k 20 \
      -bootstrap \
      -seed ${RANDOM} > /dev/null
  done
done
```

* **`-i ...practico_sin_out_5k.treemix.frq.gz`**: Matriz de conteos alélicos de entrada.

* **`-m ${m}`**: Número de eventos de migración (flechas de flujo génico) a modelar.

* **`-root Nan_NOR`**: Fija a *Nothofagus antarctica* (`Nan_NOR`) como grupo basal para enraizar la topología del subgénero *Nothofagus*.

* **`-k 20`**: Agrupa los SNPs en bloques de 20 variantes para controlar el desequilibrio de ligamiento (LD).

* **`-bootstrap`**: Realiza remuestreo *bootstrap* por bloques entre réplicas, generando la variación necesaria en la verosimilitud ($\text{SD} > 0$) para calcular el estadístico de segundo orden de Evanno ($\Delta m$).

### Paso 2: Empaquetar las salidas y evaluar $\Delta m$ en la plataforma web OptM

Comprime los archivos de salida en un `.zip` plano (sin subcarpetas) para descargarlo a tu computador:

```bash
zip -j optm_practico_web.zip optm_out/*
```

Abre una terminal **en tu computador local** (no en el servidor) y descarga el archivo comprimido *(reemplaza `studentXX` por tu usuario asignado)*:

```bash
scp -P 4603 studentXX@leftraru.nlhpc.cl:~/day04/treemix/optm_practico_web.zip ./
```

1. Ingresa en tu navegador a la aplicación web de **OptM** (`https://rfitak.shinyapps.io/OptM/`).

2. Sube el archivo `optm_practico_web.zip` en la pestaña *Input Data* y revisa los gráficos generados en *Evanno Method*.

3. **¿Qué deberías ver?** Un incremento claro en la verosimilitud media ($L(m)$) acompañado de un pico máximo definido de $\Delta m$, que indica el número óptimo de eventos de migración ($m$) respaldado por los datos.

## 4. Inferencia del grafo final y visualización en R

Una vez identificado el valor óptimo de $m$ (por ejemplo, $m = 1$), ejecutamos TreeMix con este parámetro y visualizamos tanto la topología con el vector de migración como la matriz de residuos.

### Paso 1: Correr TreeMix con $m = 1$

En la terminal del servidor (`~/day04/treemix`), ejecuta:

```bash
treemix -i /home/courses/student23/02treemix/sin_outgroup/practico_sin_out_5k.treemix.frq.gz \
  -m 1 \
  -o practico_m1 \
  -root Nan_NOR \
  -k 20
```

### Paso 2: Generar los gráficos del árbol y residuos en R

Ejecuta el siguiente bloque con `Rscript` para guardar en alta resolución tanto el árbol de migración como la matriz de covarianza residual:

```bash
Rscript -e '
source("plotting_funcs.R")

png("arbol_practico_m1.png", width = 1600, height = 1000, res = 200)
plot_tree("practico_m1")
dev.off()

png("residuos_practico_m1.png", width = 1600, height = 1000, res = 200)
plot_resid("practico_m1", "pop.list")
dev.off()
'
```

### Paso 3: Revisar las imágenes generadas

* **Si trabajas mediante Visual Studio Code (VS Code):** Haz doble clic sobre `arbol_practico_m1.png` y `residuos_practico_m1.png` en el explorador de archivos izquierdo para previsualizarlos.

* **Si trabajas por terminal y quieres descargarlos a tu computador:**

  ```bash
  scp -P 4603 studentXX@leftraru.nlhpc.cl:~/day04/treemix/*.png ./
  ```

## 5. Interpretación y discusión en clase

Observa atentamente tus gráficos y discute con tus compañeros:

1. **Topología y relaciones evolutivas:**

   ¿Coinciden las agrupaciones obtenidas en el árbol (por ejemplo, el clado de especies perennifolias *N. betuloides*, *N. dombeyi* y *N. nitida* frente a las caducifolias *N. pumilio* y *N. antarctica*) con la taxonomía y distribución ecológica del subgénero *Nothofagus*?

2. **Dirección e intensidad del flujo génico ($w$):**

   En `arbol_practico_m1.png`, ¿entre qué taxones o ramas ancestrales aparece la flecha de migración? ¿Qué porcentaje de ancestría introgresada indica el color de la flecha según la escala de *Migration weight* ($w$)?

3. **Evaluación de ajuste mediante residuos:**

   En `residuos_practico_m1.png`, los valores positivos (tonos oscuros/rojos) indican pares de poblaciones más emparentadas en los datos reales de lo que predice el árbol, mientras que los valores negativos indican menor parentesco del esperado. ¿Quedan pares con residuos altos tras añadir $m = 1$, o el modelo explica adecuadamente la covarianza entre especies?

4. **Rol del remuestreo *bootstrap* en OptM:**

   ¿Por qué es indispensable incluir `-bootstrap` al generar las réplicas para OptM en conjuntos de datos pequeños? ¿Qué ocurriría con el cálculo de $\Delta m = \frac{\text{Mean}(|L''(m)|)}{\text{SD}(L(m))}$ si todas las réplicas convergieran exactamente al mismo valor de verosimilitud?