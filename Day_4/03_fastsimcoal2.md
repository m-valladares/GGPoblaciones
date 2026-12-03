# Taller: Inferencia demográfica basada en modelos con fastsimcoal2

**Día 4 (tarde) · Modelo de estudio:** *Rattus rattus*, población de Santiago

**Objetivos:**
1. Revisar la calidad de un SFS antes de usarlo (y ver qué pasa cuando no se filtra).
2. Contrastar dos hipótesis explícitas: población de tamaño **constante** frente a un **cuello de botella** (la invasión).
3. Elegir el modelo con réplicas y AIC, y graficar la historia demográfica.

Moisés ya mostró métodos **sin modelo** (StairwayPlot, GONE) que describen cómo cambió Ne. Aquí hacemos lo complementario: **definimos escenarios y los comparamos**.

 ---

## 0. Inicio de sesión y ambiente

```bash
srun -p labs --pty --mem=2G -n 1 -c 1 --time=02:00:00 /bin/bash

module load miniconda3
eval "$(conda shell.bash hook)"
conda activate /home/courses/student26/bin_taller/env_ggp
export LANG=C.UTF-8

S=/home/courses/student26/bin_taller/scripts
mkdir -p ~/Day04_fsc/fsc_taller/logs && cd ~/Day04_fsc
ln -s /home/courses/student26/Day04_fsc/Data Data
cd fsc_taller
cp ../Data/Santiago_MAFpop0.obs .
ls -l
```

## 1. El input: el SFS

fastsimcoal2 no lee secuencias: resume toda la variación en el **espectro de frecuencias alélicas (SFS)**, un histograma de cuántos sitios tienen el alelo en 0, 1, 2… copias.

### 1.1 ¿Plegado o desplegado?

- **Desplegado (unfolded, `_DAFpop0.obs`):** cuenta el alelo **derivado**. Requiere saber cuál es el ancestral, usando un grupo externo.
- **Plegado (folded, `_MAFpop0.obs`):** cuenta el alelo **menor**. No necesita grupo externo.

**Usamos el SFS plegado.** Al construir este SFS, la identidad del grupo externo no era segura, y un error de polarización mueve sitios de frecuencia baja a frecuencia alta. Eso aparece como una "U" en el extremo derecho del SFS desplegado. El plegado es robusto a ese error.

El SFS se construyó con ANGSD desde los BAM (baja cobertura), sumando probabilidades de genotipo. Por eso tiene decimales.

```bash
cat Santiago_MAFpop0.obs
```

- `d0_0`: sitios monomórficos (¡la mayoría!)
- `d0_1`: singletons (el alelo menor aparece 1 vez entre los 14 cromosomas)
- … hasta `d0_7`: el alelo menor está en 7 de 14 copias

### 1.2 Ejercicio: control de calidad del SFS

En `../Data/Santiago_SFS_sin_filtros.obs` hay un SFS de la **misma población**, construido sin filtros de profundidad, sin `-minInd` y sin excluir parálogos. Comparémoslos:

```bash
cat <<'EOL' > qc_sfs.R
suppressPackageStartupMessages({ library(ggplot2) })
options(bitmapType = "cairo")
lee <- function(f) as.numeric(strsplit(readLines(f)[3], "\\s+")[[1]])
viejo <- lee("../Data/Santiago_SFS_sin_filtros.obs")      # desplegado, 0..14
nuevo <- lee("Santiago_MAFpop0.obs")                      # plegado, 0..7
n <- 14
plegar <- function(x) { f <- x[1:(n/2 + 1)]; for (i in 1:(n/2)) if (i != n/2) f[i + 1] <- x[i + 1] + x[n - i + 1]; f }
viejo_f <- plegar(viejo)

cat(sprintf("Sitios monomórficos: viejo = %s | corregido = %s\n",
            format(viejo[1], big.mark = "."), format(round(nuevo[1]), big.mark = ".")))
d <- rbind(data.frame(clase = 1:7, prop = viejo_f[2:8] / sum(viejo_f[2:8]), SFS = "Sin filtros"),
           data.frame(clase = 1:7, prop = nuevo[2:8] / sum(nuevo[2:8]), SFS = "Corregido"))
p <- ggplot(d, aes(factor(clase), prop, fill = SFS)) + geom_col(position = "dodge") +
  labs(x = "Copias del alelo menor (de 14)", y = "Proporción de sitios polimórficos",
       title = "Control de calidad del SFS – Santiago") + theme_minimal(base_size = 13)
ggsave("QC_SFS.png", p, width = 8, height = 5, bg = "white")
cat("Listo: QC_SFS.png\n")
EOL
Rscript qc_sfs.R
```

**Preguntas:**
1. **El denominador.** El SFS sin filtros tiene ~70 veces menos sitios monomórficos. Si la diversidad por sitio es (sitios variables) / (sitios totales), ¿qué le pasa a π? ¿Y al Ne que estima fastsimcoal2?
2. **La clase central.** En el SFS sin filtros, ¿se ve un exceso en la clase 7 (n/2)? Un sitio que en realidad son dos copias del genoma (**parálogo** o duplicación colapsada) aparece como heterocigoto en todos los individuos y se acumula justo en n/2.
3. ¿Qué filtros lo corrigen? Profundidad mínima y máxima, `-minInd`, `-C 50 -baq 1` y exclusión de sitios con exceso de heterocigosidad.

> Este es probablemente el paso más importante si van a construir su propio SFS: un SFS con artefactos produce fechas y tamaños equivocados **sin dar ningún error**.

## 2. Definir los modelos

Para hablar con fastsimcoal2 se necesitan dos archivos con el **mismo prefijo** que el `.obs`:

- `.tpl` (**el plano**): cuántas poblaciones, tamaños y qué eventos ocurrieron hacia el pasado.
- `.est` (**las reglas de búsqueda**): entre qué valores buscar cada parámetro.

**Tres reglas que causan el 90% de los errores:** el `.obs` debe llamarse `<prefijo>_MAFpop0.obs`; nada de espacios en nombres; el prefijo del `.tpl`, `.est` y `.obs` debe ser idéntico.

### 2.1 Unidades y supuestos

- fastsimcoal2 trabaja en **copias haploides**: un Ne de 190.000 diploides es `NCUR = 380000`.
- **Tasa de mutación:** μ = 2,96 × 10⁻⁹ por sitio por generación (Yu et al. 2022, a partir de Deinum et al. 2015).
- **Tiempo generacional:** 0,5 años.

> **¿Por qué importa el μ?** Ne y los tiempos escalan con 1/μ. El año pasado este taller usaba μ = 2,5 × 10⁻⁸, unas 8 veces más: con el mismo SFS, eso da tamaños y tiempos 8 veces menores. El μ no es un detalle: define la escala de toda la historia.

Con π ≈ 0,0023 en Santiago: Ne ≈ π / (4μ) ≈ 190.000 diploides. Por eso los rangos de búsqueda van de 10⁴ a 2 × 10⁶ copias.

### 2.2 Modelo A: tamaño constante (hipótesis nula)

```bash
cat <<EOL > Santiago_CONST.tpl
//Number of population samples (demes)
1
//Population effective sizes (number of genes)
NCUR
//Sample sizes
14
//Growth rates
0
//Number of migration matrices
0
//historical event: time, source, sink, migrants, new size, new growth rate, migr. matrix
0 historical event
//Number of independent loci [chromosome]
1 0
//Per chromosome: Number of contiguous linkage Block
1
//per Block: data type, num loci, rec. rate and mut rate + optional parameters
FREQ 1 0 2.96e-9 OUTEXP
EOL

cat <<EOL > Santiago_CONST.est
// Priors and rules file
[PARAMETERS]
//#isInt? #name #dist.#min #max
1 NCUR logunif 10000 2000000 output

[RULES]

[COMPLEX PARAMETERS]
EOL
```

`OUTEXP` le pide a fastsimcoal2 que escriba el SFS **esperado** bajo los mejores parámetros, para compararlo con el observado (sección 4.3).

### 2.3 Modelo B: cuello de botella (la invasión)

Hacia el pasado: la población actual (NCUR) se reduce a NBOT hace TBOT generaciones, se mantiene así LBOT generaciones y antes era NANC.

```bash
cat <<EOL > Santiago_BOT1.tpl
//Number of population samples (demes)
1
//Population effective sizes (number of genes)
NCUR
//Sample sizes
14
//Growth rates
0
//Number of migration matrices
0
//historical event: time, source, sink, migrants, new size, new growth rate, migr. matrix
2 historical event
TBOT 0 0 0 RESBOT 0 0
TEND 0 0 0 RESANC 0 0
//Number of independent loci [chromosome]
1 0
//Per chromosome: Number of contiguous linkage Block
1
//per Block: data type, num loci, rec. rate and mut rate + optional parameters
FREQ 1 0 2.96e-9 OUTEXP
EOL

cat <<EOL > Santiago_BOT1.est
// Priors and rules file
[PARAMETERS]
//#isInt? #name #dist.#min #max
1 NANC logunif 10000 2000000 output
1 NCUR logunif 10000 2000000 output
1 NBOT logunif 100 100000 output
1 TBOT unif 10 2000 output
1 LBOT unif 1 100 output

[RULES]

[COMPLEX PARAMETERS]
0 TEND = TBOT + LBOT output
0 RESBOT = NBOT / NCUR hide
0 RESANC = NANC / NBOT hide
EOL
```

- **Los eventos usan proporciones, no tamaños absolutos:** `RESBOT = NBOT / NCUR` es "a qué fracción se redujo".
- **`TEND = TBOT + LBOT`** garantiza que el fin del cuello de botella sea siempre más antiguo que el inicio. Sin esa regla, el optimizador podría probar un fin "en el futuro".
- `logunif` para tamaños (igual de probable 10³ que 10⁵); `unif` para tiempos.

## 3. Correr con réplicas (sbatch)

El optimizador de fastsimcoal2 puede quedar atrapado en **óptimos locales**. Por eso se corre muchas veces de forma independiente y se elige la mejor corrida. En investigación se usan 50–100 réplicas por modelo; aquí, 5.

```bash
cp $S/lanzar_fsc.sh .
cat lanzar_fsc.sh          # revísenlo: es un job array de SLURM (día 1)

sbatch lanzar_fsc.sh CONST
sbatch lanzar_fsc.sh BOT1
squeue -u $USER            # ver el avance
```

Mientras corren (~20–40 min), pasamos a la teoría. Si algo falla, hay resultados de respaldo:

```bash
# SOLO si sus réplicas no terminaron:
# cp -r ../Data/respaldo/CONST ../Data/respaldo/BOT1 .
```

## 4. Resultados

### 4.1 Elegir el modelo

```bash
python $S/resumen_fsc.py Santiago CONST BOT1
```

El script:
1. Elige la mejor réplica de cada modelo.
2. Calcula **AIC = 2k − 2 ln(L)**. fastsimcoal2 reporta log₁₀(L), así que hay que multiplicar por ln(10) ≈ 2,303. Es un error frecuente comparar log₁₀ directamente.
3. Calcula ΔAIC y pesos de Akaike, y copia la mejor réplica a `Santiago_CONST/` y `Santiago_BOT1/`.

**Preguntas:**
- ¿Cuánto varían las 5 réplicas de un mismo modelo (columnas "mejor" y "peor")? ¿Qué pasaría si hubieran corrido solo una?
- ¿Qué modelo gana? ¿Por cuánto (ΔAIC)?

> **Cuidado con el AIC.** Los SNPs de un genoma están ligados, así que la verosimilitud es **compuesta**: el AIC sirve para **ordenar** modelos, pero no es una prueba exacta. Para intervalos de confianza se usa **bootstrap por bloques**: remuestrear bloques del genoma, rehacer el SFS y re-estimar.

### 4.2 Graficar la historia

```bash
cat Santiago_BOT1/Santiago_BOT1.bestlhoods
Rscript $S/plot_best_blocks_gg.R mejores_modelos.csv 0.5 esquemas
```

Abran `esquemas/Santiago_BOT1_esquema.png`. El ancho de cada bloque es proporcional a log₁₀(Ne) y las líneas marcan los eventos en años.

### 4.3 ¿El modelo ajusta los datos?

Un buen AIC no basta: el mejor modelo podría ser "el menos malo". Comparamos el SFS esperado con el observado:

```bash
cat <<'EOL' > ajuste.R
suppressPackageStartupMessages(library(ggplot2)); options(bitmapType = "cairo")
lee <- function(f) as.numeric(strsplit(readLines(f)[3], "\\s+")[[1]])
obs <- lee("Santiago_MAFpop0.obs")
d <- NULL
for (m in c("CONST", "BOT1")) {
  f <- Sys.glob(sprintf("Santiago_%s/Santiago_%s_MAFpop0.txt", m, m))
  if (!length(f)) next
  e <- as.numeric(strsplit(readLines(f[1])[2], "\\s+")[[1]])
  e <- e[is.finite(e)]
  d <- rbind(d, data.frame(clase = 1:7, prop = e[2:8] / sum(e[2:8]), SFS = paste("Esperado", m)))
}
d <- rbind(d, data.frame(clase = 1:7, prop = obs[2:8] / sum(obs[2:8]), SFS = "Observado"))
p <- ggplot(d, aes(factor(clase), prop, fill = SFS)) + geom_col(position = "dodge") +
  labs(x = "Copias del alelo menor (de 14)", y = "Proporción de sitios polimórficos",
       title = "Ajuste: SFS observado vs. esperado") + theme_minimal(base_size = 13)
ggsave("Ajuste_SFS.png", p, width = 8, height = 5, bg = "white"); cat("Listo: Ajuste_SFS.png\n")
EOL
Rscript ajuste.R
```

¿Qué clase del SFS ajusta peor cada modelo? Santiago tiene un **exceso fuerte de singletons**: ¿lo captura el cuello de botella simple, o haría falta un modelo con expansión reciente?

**Importante para el día 5:** el archivo `Santiago_BOT1/Santiago_BOT1.bestlhoods` lo usaremos para simular datos neutrales y calibrar los umbrales de selección. **No lo borren.**

**Referencias:** Excoffier et al. 2013 (*PLoS Genet*); Yu et al. 2022 (*Nat Commun*); Deinum et al. 2015 (*Mol Biol Evol*).
