# Runs of Homozygosity (ROH) y carga genética

**Día 3 (tarde) · Modelo de estudio:** *Rattus rattus*, cromosoma 9, 4 poblaciones (Santiago, Brasil, Argentina, Madre de Dios)

**Objetivos:**
1. Inferir la historia demográfica reciente (cuellos de botella frente a estabilidad) calculando segmentos de homocigosis continuos en el genoma.
2. Usar la anotación funcional (SnpEff) para estimar la **carga genética** y preguntar: ¿las variantes deletéreas en homocigosis se concentran dentro de los ROH?

> **Cómo leer este práctico**
> - Los bloques que dicen `bash` son **comandos**: se copian y se pegan en la terminal.
> - Los bloques que dicen `text` son **salidas de ejemplo** o fragmentos de archivos: **no se copian**, son para comparar con lo que les salga a ustedes.
> - Cada bloque que genera archivos parte con `cd ~/Day03_ROH/Resultados`. Todo lo que producimos queda en `Resultados/`. La carpeta `Data/` es del instructor y es de **solo lectura**.

 ---

## ¿Qué es un ROH?

Un ROH (*Run of Homozygosity*) es un tramo largo de ADN donde las dos copias del cromosoma son idénticas.

**¿Por qué ocurre?** Porque el individuo heredó el mismo segmento cromosómico de su padre y de su madre, quienes a su vez lo heredaron de un **ancestro común reciente**.

- **ROH cortos y fragmentados:** indican ancestros comunes muy antiguos (la recombinación ha tenido tiempo de romper los bloques). Típicos de poblaciones grandes y diversas.
- **ROH largos:** indican endogamia reciente o cuellos de botella severos (efecto fundador). Típicos de invasiones recientes o aislamiento.

### ¿Cuánto tiempo representa un ROH?

> **Recuadro: ¿qué es un Morgan?**
> El Morgan (M) es la unidad de **distancia genética**, no física. Dos puntos están a **1 centiMorgan (cM)** si, en cada meiosis, hay un 1 % de probabilidad de que ocurra un entrecruzamiento entre ellos. Un Morgan (100 cM) es la distancia en la que se espera, en promedio, un entrecruzamiento por meiosis.
> Para pasar de distancia genética a física necesitamos la **tasa de recombinación** del organismo. En rata es de ~0,6 cM por megabase (Mb), es decir, 1 cM ≈ 1,7 Mb. Es un promedio de todo el genoma, obtenido de mapas de ligamiento (Jensen-Seaman et al. 2004); la tasa real varía a lo largo de cada cromosoma.

![El cromosoma como una cuerda que se corta en cada meiosis](Images/ROH_cuerda.png)

Si el ancestro común vivió hace *g* generaciones, el segmento pasó por *2g* meiosis (*g* por el lado del padre y *g* por el de la madre). En cada meiosis, la recombinación lo puede cortar, así que su largo esperado es:

$$
L \approx \frac{1}{2g}\ \text{Morgans}
\qquad\Longleftrightarrow\qquad
g \approx \frac{1}{2L}
$$

**Ejemplo:** un ROH de 300 kb = 0,3 Mb × 0,6 cM/Mb = 0,18 cM = 0,0018 M. Entonces *g* ≈ 1 / (2 × 0,0018) ≈ 278 generaciones. Con 2 generaciones por año, ≈ 139 años.

| Largo del ROH | Ancestro común hace… | A 2 generaciones por año |
|---|---|---|
| 100 kb | ~830 generaciones | ~420 años |
| 150 kb | ~560 generaciones | ~280 años |
| 300 kb | ~280 generaciones | ~140 años |
| 500 kb | ~170 generaciones | ~83 años |
| 1 Mb | ~83 generaciones | ~42 años |
| 5 Mb | ~17 generaciones | ~8 años |

![Largo del ROH frente a la antigüedad del ancestro común](Images/ROH_largo_y_tiempo.png)

Es un **valor esperado**: la distribución real es muy amplia (un ROH de un ancestro dado puede medir la mitad o el doble). Aun así, da una idea. La rata llegó a Sudamérica hace ~500 años (~1.000 generaciones), lo que corresponde a un ROH esperado de solo ~80 kb. Por eso usaremos tres clases:

- **< 100 kb:** ancestro común de antes o cerca de la introducción (> ~400 años).
- **100–500 kb:** endogamia posterior a la introducción (~80–400 años).
- **> 500 kb:** endogamia reciente (< ~80 años).

> **¿Por qué no usamos los cortes de 1, 2, 4 u 8 Mb que aparecen en muchos papers?** Esos cortes vienen de humanos y de ganado. En ganado, además, el mínimo de 1 Mb se debe a los chips de SNPs, que tienen pocos marcadores y no detectan ROH cortos. Un largo en Mb significa cosas distintas según la tasa de recombinación de cada especie: en humanos es ~1,2 cM/Mb y en rata ~0,6 cM/Mb, así que, para un ancestro de la misma antigüedad, el ROH de rata mide el doble. Si a eso se suman las 2 generaciones por año, un ROH de más de 5 Mb en rata equivale a un ancestro de hace ~8 años (padres emparentados). Los cortes se eligen según la especie y la pregunta, y siempre se reportan.

## 1. Configuración del entorno

Primero solicitamos un nodo de cómputo (si no estamos ya en uno).

```bash
# 1. Solicitar recursos (si ya tienen una sesión activa, salten este paso)
srun -p mi100 --reservation=mi100_genom --pty --mem=2G -n 1 -c 1 --time=02:00:00 /bin/bash
```

Luego activamos el ambiente

```bash
# 2. Activar el ambiente del curso (ver 00_Ambiente_de_trabajo.md)
module load miniconda3
eval "$(conda shell.bash hook)"
conda activate /home/courses/student26/bin_taller/env_ggp
export LANG=C.UTF-8          # para que las tildes salgan bien en los gráficos

# 3. Atajo a los scripts del curso
S=/home/courses/student26/bin_taller/scripts

# Verificar la versión de bcftools
bcftools --version | head -1        # debe decir 1.21
```

¿Qué pide `srun`? La partición `mi100` (`-p`), dentro de ella la reserva que el NLHPC creó para el curso (`--reservation=mi100_genom`), 2 GB de memoria, 1 tarea con 1 CPU, por un tiempo máximo. Si lo olvidan, quedan trabajando en el **nodo de login**, que es compartido por todos los usuarios del NLHPC: no corran análisis ahí.

## 2. Preparación de datos

Creamos una carpeta exclusiva para este análisis y enlazamos los datos del cromosoma 9:

```bash
# 1. Crear directorio de trabajo
mkdir -p ~/Day03_ROH/Resultados
cd ~/Day03_ROH

# 2. Enlazar los datos del instructor (solo lectura)
ln -s /home/courses/student26/Day03_ROH/Data Data

# 3. Desde ahora trabajamos SIEMPRE en Resultados
cd ~/Day03_ROH/Resultados
ls -l ../Data/
```

¿Por qué `../Data/` con barra al final? `Data` es un **enlace simbólico** (un acceso directo). Sin la barra, `ls -l` muestra el enlace mismo (`Data -> /home/courses/...`); con la barra, muestra lo que hay adentro.

Deberían ver:
- `dataset_taller_chr9.vcf.gz`: variantes de 26 individuos en el cromosoma 9.
- `dataset_taller_chr9.ann.vcf.gz`: las mismas variantes, anotadas con SnpEff (Parte 2).
- `popmap.txt`: a qué población pertenece cada individuo.

### ¿De dónde vienen estos datos?

Son genomas completos de *Rattus rattus* secuenciados a **baja cobertura**, alineados contra el genoma de referencia de la especie (Rrattus_CSIRO_v1, GCF_011064425.1). Usamos solo el **cromosoma 9** (NC_046162.1, ~96,7 Mb) para que los análisis corran en clase.

| Población | Individuos | Profundidad promedio por individuo |
|---|---|---|
| Santiago (Chile) | 7 | 3,0–4,0× |
| Brasil | 7 | 3,2–4,1× |
| Madre de Dios (Perú) | 7 | 3,4–5,7× |
| Argentina | 5 | 4,0–6,2× |

**Cómo se llamaron las variantes.** Con `bcftools mpileup` + `bcftools call -m`, usando solo lecturas con calidad de mapeo ≥ 10 y bases con calidad ≥ 30, y sin indels. El llamado se hizo con todos los individuos del proyecto juntos, no solo con estos 26.

**Qué filtros tiene el VCF de hoy:**
- Solo **SNPs bialélicos** (dos alelos por sitio).
- **QUAL > 30**: el programa está razonablemente seguro de que el sitio es variable.
- **Menos de 10 % de genotipos faltantes** por sitio.
- **Frecuencia del alelo menor (MAF) ≥ 5 %**, calculada en los 56 individuos del proyecto que pasaron el control de calidad. Este filtro venía de un análisis anterior (estructura poblacional) y lo vamos a discutir el viernes: para buscar selección **no** conviene, porque borra las variantes raras. Para los ROH de hoy importa poco: el modelo trabaja con menos sitios, pero los tramos homocigotos largos se siguen viendo.
- **Sin** filtro de equilibrio de Hardy-Weinberg ni poda por desequilibrio de ligamiento. Una poda por LD dejaría SNPs separados y rompería justamente los tramos que buscamos.

> **Ojo:** al quedarnos con 26 de los 56 individuos aparecen variantes que son raras *dentro de este subconjunto*. Por eso el filtro de MAF no se nota a simple vista en el VCF de hoy.

### ¿Por qué genotipos llamados y no verosimilitudes, con 3–6×?

Con baja cobertura, la alternativa más segura es no llamar genotipos y trabajar con sus **probabilidades** (ANGSD, que usaremos mañana para el SFS). Hoy usamos genotipos llamados porque son más simples y los acepta cualquier programa, incluido `bcftools roh`. Pero con 3–6× la elección importa, y hay que saber dónde está el riesgo.

Un heterocigoto tiene un alelo de cada tipo. Si el sitio tiene *d* lecturas y cada una sale al azar de uno de los dos cromosomas, la probabilidad de que **todas** vengan del mismo cromosoma, y el heterocigoto se lea como homocigoto, es:

$$P(\text{perder el heterocigoto}) = 2 \times \left(\tfrac{1}{2}\right)^{d}$$

- $\left(\tfrac{1}{2}\right)^{d}$: probabilidad de que las *d* lecturas vengan todas del cromosoma materno.
- $\times 2$: lo mismo puede pasar con el paterno.

| Lecturas en el sitio (*d*) | 2 | 3 | 4 | 6 |
|---|---|---|---|---|
| Probabilidad de perder el heterocigoto | 0,50 | 0,25 | 0,125 | 0,03 |

Con 3–4× de promedio, muchos sitios tienen 2 o 3 lecturas. Uno de cada cuatro heterocigotos puede leerse como homocigoto. Eso **alarga los ROH** e infla la homocigosis.

> **Pero el programa de llamado "rellena".** `bcftools call` no decide solo con las lecturas: también usa la frecuencia del alelo en la población (un *prior*). Si un alelo es común, a un individuo con una sola lectura le puede asignar un heterocigoto que las lecturas no pueden mostrar. En este VCF, **el 25 % de los genotipos con 1 sola lectura están llamados como heterocigotos**. Parte de los heterocigotos que vemos a baja profundidad son una inferencia, no una observación.
>
> **Consecuencia:** con 3–6×, el F_ROH depende de cómo se trate la incertidumbre del genotipo. En estos mismos datos, `bcftools roh` con genotipos llamados (`-G30`) da F_ROH de 0,02–0,13, y con verosimilitudes (sin `-G30`) da 0,15–0,66. Con genotipos llamados, el F_ROH **sube con la profundidad** de cada individuo, una señal técnica; con verosimilitudes no. Comparen poblaciones solo con el mismo método, y desconfíen de los valores absolutos.

Por eso usamos `--ignore-homref`, por eso al final revisamos la profundidad de cada individuo, y por eso Santiago y Brasil (las coberturas más bajas) merecen más cautela.

Miremos rápido el VCF:

```bash
cd ~/Day03_ROH/Resultados
bcftools query -l ../Data/dataset_taller_chr9.vcf.gz | head        # nombres de los individuos
bcftools view -H ../Data/dataset_taller_chr9.vcf.gz | wc -l         # número de SNPs
cut -f2 ../Data/popmap.txt | sort | uniq -c                          # individuos por población
```

Van a ver este aviso cada vez que lean el VCF:

> [!NOTE]
> ```text
> [W::bcf_hdr_check_sanity] MQ should be declared as Type=Float
> ```

Es solo una advertencia. El encabezado del VCF declara el campo `MQ` (calidad de mapeo) como número entero, cuando en realidad es decimal. No afecta los genotipos ni los análisis de hoy; pueden ignorarla.

También van a ver a veces `Broken pipe` o `write error` después de un comando que termina en `head`. Tampoco es un error: `head` cierra la salida apenas imprime sus líneas, y el comando anterior avisa que no pudo seguir escribiendo.

## Parte 1: ROH

### 3. Ejecución de bcftools roh

Calcularemos los bloques de homocigosis usando un **Modelo Oculto de Markov (HMM)**. El modelo recorre el cromosoma y, en cada sitio, decide si el individuo está en un tramo "autocigoto" (ambas copias del mismo ancestro, es decir, un ROH) o "no autocigoto". Para decidir usa los genotipos y las frecuencias alélicas de la población: un homocigoto para un alelo común aporta poca evidencia de ROH, uno para un alelo raro aporta mucha.

```bash
cd ~/Day03_ROH/Resultados
# -G30: usar los genotipos (GT) asumiendo una calidad Phred de 30
# -e -: estimar las frecuencias alélicas a partir de las mismas muestras
# --ignore-homref: ignorar los homocigotos para el alelo de referencia (vital con baja cobertura, aquí 3–6×)
bcftools roh -G30 -e - --ignore-homref -o output_roh_raw.txt ../Data/dataset_taller_chr9.vcf.gz
```

¿Por qué `--ignore-homref`? Con baja cobertura, muchos sitios aparecen como homocigotos para la referencia simplemente porque no hubo lecturas del otro alelo. Ignorarlos evita que el modelo "vea" homocigosis donde solo hay falta de datos.

Al terminar, bcftools informa algo así:

> [!NOTE]
> ```text
> Number of lines total/processed: 722689/272224
> ```

El VCF tiene 722.689 SNPs, pero el modelo usó 272.224. La diferencia son los sitios descartados por `--ignore-homref`: aquellos donde el individuo era homocigoto para la referencia. No es un error.

La salida mezcla dos tipos de líneas: `ST` (el estado de cada sitio) y `RG` (las regiones). Nos quedamos con las regiones:

```bash
cd ~/Day03_ROH/Resultados
grep "^RG" output_roh_raw.txt > output_roh_clean.txt

# Revisar las primeras líneas
head -n 5 output_roh_clean.txt
```

Las columnas de `output_roh_clean.txt` son:

| Columna | Contenido |
|---|---|
| 1 | `RG` (región) |
| 2 | muestra |
| 3 | cromosoma |
| 4 | inicio (pb) |
| 5 | fin (pb) |
| 6 | **largo (pb)** |
| 7 | número de marcadores |
| 8 | calidad promedio |

¿Cuántos ROH tiene cada individuo y cuál es el más largo?

```bash
cd ~/Day03_ROH/Resultados
awk '{n[$2]++; if ($6 > max[$2]) max[$2] = $6} END {for (s in n) print s, n[s], max[s]}' output_roh_clean.txt | sort -k2,2nr | head
```

¿Cuántos ROH hay en cada clase de largo, y cuáles son los más largos?

```bash
cd ~/Day03_ROH/Resultados
awk '{L=$6; c = (L<1e5)?"1_<100kb":(L<5e5)?"2_100-500kb":(L<1e6)?"3_0.5-1Mb":"4_>1Mb"; n[c]++} END {for (k in n) print k, n[k]}' output_roh_clean.txt | sort
sort -k6,6nr output_roh_clean.txt | head -5 | cut -f2-6     # los 5 ROH más largos, con su posición
```

Fíjense en dos cosas:
- **No hay ROH de más de 1 Mb.** No hubo endogamia de las últimas decenas de generaciones en ninguna población (o, a baja cobertura, los errores de genotipo cortaron los ROH largos en pedazos).
- **Dos de los cinco ROH más largos tienen casi el mismo largo y la misma posición en individuos distintos.** Si fuera endogamia de cada individuo, cada uno tendría sus ROH en lugares distintos. Un ROH compartido por varios individuos apunta a un rasgo de la **región**: baja recombinación, baja diversidad, o un haplotipo que aumentó de frecuencia en la población. Lo revisamos en el caso para discutir, al final de la Parte 1.

> ⚠️ **Ojo con la baja cobertura.** A 3–6× los genotipos son inciertos: se pierden heterocigotos (lo que alarga los ROH) y el programa de llamado agrega otros por el prior (lo que los corta). En estos datos, con `-G30`, el F_ROH sube con la profundidad de cada individuo (sección 2). Comparen poblaciones con coberturas similares o usen métodos basados en verosimilitudes de genotipo.

### 3.1 ¿Cuánta heterocigosis tolera un ROH?

Un ROH real casi nunca es 100 % homocigoto: hay errores de secuenciación, de genotipado y mutaciones nuevas dentro del tramo. Por eso todos los métodos permiten cierta **tolerancia**, y el resultado depende de cómo se defina.

- **Por ventanas (PLINK, `--homozyg`):** recorre el genoma en ventanas de un número fijo de SNPs y permite un número fijo de heterocigotos por ventana (`--homozyg-window-het 1`) y de datos faltantes (`--homozyg-window-missing`). Además exige un largo mínimo (`--homozyg-kb`) y una densidad mínima de SNPs (`--homozyg-density`). La tolerancia es un **umbral explícito** que uno elige.
- **Con un modelo probabilístico (bcftools roh, el que usamos):** no hay un número fijo de heterocigotos permitidos. El HMM pondera cada sitio: un heterocigoto aislado, de baja calidad o en un alelo muy común, no alcanza a cortar el ROH, porque es más probable que sea un error que el fin del tramo. Con `-G30` le decimos que asuma una tasa de error de genotipo de 10⁻³ (Phred 30), y ese es parte del margen. La columna 8 (calidad) indica cuán seguro está el modelo de cada ROH.

**Consecuencia práctica:** los ROH (y el F_ROH) dependen de los parámetros. Siempre reporten con qué programa y parámetros los definieron, y no comparen valores absolutos entre estudios que usaron métodos distintos. Sí pueden comparar poblaciones dentro de un mismo análisis.

### 4. Visualización: barras apiladas y dispersión

Generaremos un gráfico de barras apiladas que clasifica la endogamia en tres categorías de tamaño, usando los cortes de la tabla del inicio:

- Corto (< 100 kb)
- Medio (100–500 kb)
- Largo (> 500 kb)

#### 4.1 Crear los scripts de R

Copien y peguen el siguiente bloque completo en la terminal para generar el archivo `plot_roh_stacked.R`:

```bash
cd ~/Day03_ROH/Resultados
cat <<'EOL' > plot_roh_stacked.R
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tidyr)
})

# Fix para servidor sin pantalla
options(bitmapType = 'cairo')

# --- 1. Cargar datos ---
roh <- read_tsv("output_roh_clean.txt", col_names = FALSE, show_col_types = FALSE) %>%
  select(X2, X3, X6) %>%
  rename(Sample = X2, Chr = X3, Length = X6)

popmap <- read_tsv("../Data/popmap.txt", col_names = c("Sample", "Pop"), show_col_types = FALSE)

# --- 2. Clasificar los ROH (escala fina) ---
# Clasificamos según el largo del segmento en pares de bases
roh_classified <- roh %>%
  mutate(Class = case_when(
    Length < 100000  ~ "1. Corto (<100 kb)",
    Length < 500000  ~ "2. Medio (100-500 kb)",
    TRUE             ~ "3. Largo (>500 kb)"
  )) %>%
  inner_join(popmap, by = "Sample")

# --- 3. Calcular sumas por individuo ---
roh_summary <- roh_classified %>%
  group_by(Sample, Pop, Class) %>%
  summarise(Total_Mb = sum(Length) / 1e6, .groups = 'drop')

# --- 4. Graficar ---
cat("Generando gráfico...\n")

p <- ggplot(roh_summary, aes(x = Sample, y = Total_Mb, fill = Class)) +
  geom_bar(stat = "identity", width = 0.9) +

  # Dividir por población
  facet_grid(~Pop, scales = "free_x", space = "free_x") +

  # Colores: azul (antiguo) -> amarillo -> rojo (reciente/alarma)
  scale_fill_manual(values = c("1. Corto (<100 kb)"    = "#3498db",
                               "2. Medio (100-500 kb)" = "#f1c40f",
                               "3. Largo (>500 kb)"    = "#e74c3c")) +

  labs(title = "Estructura de la endogamia (ROH)",
       subtitle = "Rojo (>500 kb) indica endogamia reciente (< ~80 años)",
       x = "Individuos",
       y = "Largo total de ROH en el chr9 (Mb)",
       fill = "Clase de ROH") +

  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
    panel.grid.major.x = element_blank(),
    strip.background = element_rect(fill = "grey90", color = NA),
    legend.position = "top"
  )

# Guardar
ggsave("ROH_Stacked_Analysis.png", p, width = 12, height = 7, bg = "white")
cat("¡Listo! Archivo generado: ROH_Stacked_Analysis.png\n")
EOL
```

También podemos graficar la dispersión: número de ROH frente a su largo total.

```bash
cd ~/Day03_ROH/Resultados
cat <<'EOL' > plot_roh.R
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
})

# Fix para clúster sin pantalla
options(bitmapType = 'cairo')

# 1. Leer datos
roh <- read_tsv("output_roh_clean.txt", col_names = FALSE, show_col_types = FALSE) %>%
  select(X2, X3, X6) %>% rename(Sample = X2, Chr = X3, Length = X6)

popmap <- read_tsv("../Data/popmap.txt", col_names = c("Sample", "Pop"), show_col_types = FALSE)

# 2. Calcular estadísticas (suma total y conteo)
roh_stats <- roh %>%
  group_by(Sample) %>%
  summarise(SROH_Mb = sum(Length) / 1e6, NROH = n()) %>%
  inner_join(popmap, by = "Sample")

cat("Generando gráficos...\n")

# 3. Gráfico de dispersión (las elipses necesitan el paquete MASS)
p1 <- ggplot(roh_stats, aes(x = NROH, y = SROH_Mb, color = Pop)) +
  geom_point(size = 4, alpha = 0.8) +
  stat_ellipse(level = 0.9, type = "t", alpha = 0.3) +
  labs(title = "Historia demográfica (ROH)",
       subtitle = "Abajo-izquierda: población grande y antigua | Arriba-derecha: cuello de botella",
       x = "Número de segmentos (NROH)", y = "Largo total (Mb)") +
  theme_minimal(base_size = 14)

# 4. Guardar
ggsave("ROH_Scatter.png", p1, width = 8, height = 6, bg = "white")
cat("¡Listo! Archivo generado: ROH_Scatter.png\n")
EOL
```

#### 4.2 Ejecutar la visualización

```bash
cd ~/Day03_ROH/Resultados
Rscript plot_roh_stacked.R
Rscript plot_roh.R
ls *.png
```

Descarguen o abran las imágenes en VS Code (carpeta `~/Day03_ROH/Resultados`).

**Preguntas** (piénsenlas antes de abrir la respuesta):

**1. ¿Qué población acumula más ROH largos (rojos)? ¿Es coherente con un efecto fundador reciente?**

<details>
<summary><b>Ver respuesta</b></summary>

En estos datos, **Madre de Dios** es la que tiene más genoma dentro de ROH. Un ROH largo significa un ancestro común reciente (pocas meiosis lo cortaron), y eso es lo que esperamos en una población que partió de pocos individuos o que está aislada: los padres comparten ancestros cercanos con más frecuencia.

Dos cautelas. Primero, ningún ROH pasa de 1 Mb: no hay señal de endogamia de las últimas generaciones, sino de parentesco algo más antiguo. Segundo, las poblaciones tienen coberturas distintas (Argentina 4–6×, Santiago y Brasil 3–4×), y con baja cobertura el F_ROH depende del método (sección 2). Madre de Dios queda primera tanto con genotipos llamados como con verosimilitudes, lo que hace esa diferencia más confiable que las otras.

</details>

**2. Brasil y Santiago tienen orígenes distintos. ¿Se diferencian en la dispersión?**

<details>
<summary><b>Ver respuesta</b></summary>

La dispersión (cuánto varían los individuos dentro de una población) dice algo distinto que el promedio. Una población grande y bien mezclada tiene individuos parecidos entre sí. Una dispersión alta indica historias familiares distintas: algunos individuos hijos de parientes y otros no, o subestructura dentro del sitio de muestreo.

Esta comparación es justa en lo técnico, porque Brasil (3,2–4,1×) y Santiago (3,0–4,0×) tienen coberturas parecidas. Si una de las dos tiene un individuo muy alejado del resto, revisen su profundidad (sección 5) antes de interpretarlo.

</details>

**3. Si un individuo tiene muchos ROH cortos pero pocos largos, ¿qué dice eso de su historia?**

<details>
<summary><b>Ver respuesta</b></summary>

Que sus padres comparten ancestros **antiguos** pero no recientes. Los ROH cortos vienen de ancestros de hace muchas generaciones, cuyos segmentos la recombinación ya fragmentó; los largos, de ancestros cercanos (ver "¿Cuánto tiempo representa un ROH?"). Muchos ROH cortos y pocos largos es la huella de una población que fue pequeña hace tiempo (un cuello de botella antiguo, como la fundación) pero en la que hoy no se cruzan parientes cercanos.

</details>

### 5. F_ROH: la endogamia en un número

La fracción del genoma dentro de ROH (F_ROH) es un estimador directo del coeficiente de endogamia:

$$
F_{ROH} = \frac{\sum \text{largo de los ROH}}{\text{largo del genoma analizado}}
$$

Aquí el "genoma analizado" es el cromosoma 9, desde el inicio hasta el último SNP.

```bash
cd ~/Day03_ROH/Resultados
LARGO=$(bcftools view -H ../Data/dataset_taller_chr9.vcf.gz | tail -1 | cut -f2)
echo "Largo analizado del chr9: $LARGO pb"
awk -v L=$LARGO '{s[$2] += $6} END {for (i in s) printf "%s\t%.4f\n", i, s[i]/L}' output_roh_clean.txt \
  | sort -k1,1 | join -t $'\t' - <(sort -k1,1 ../Data/popmap.txt) | sort -k3,3 -k2,2nr > froh_por_individuo.tsv
cat froh_por_individuo.tsv
```

¿Cuál es el F_ROH promedio de cada población?

```bash
cd ~/Day03_ROH/Resultados
awk '{s[$3] += $2; n[$3]++} END {for (p in s) printf "%s\t%.3f\n", p, s[p]/n[p]}' froh_por_individuo.tsv
```

**Miren los individuos, no solo los promedios.** ¿Hay algún individuo que se salga mucho de su población? Un valor muy alto puede ser endogamia real (por ejemplo, hijo de parientes) o un artefacto: a baja cobertura el F_ROH depende de la profundidad de cada individuo (sección 2). Para distinguirlo, revisen la profundidad promedio y el número de heterocigotos de cada muestra:

```bash
cd ~/Day03_ROH/Resultados
# Columnas: muestra, homocigotos ref, homocigotos alt, heterocigotos, profundidad promedio
bcftools stats -s - ../Data/dataset_taller_chr9.vcf.gz | grep "^PSC" | cut -f3,4,5,6,10 | sort -k5,5n
```

Si el individuo con F_ROH alto tiene una profundidad muy distinta de la del resto de su población (más alta o más baja), sospechen del artefacto antes que de la biología. En estos datos, con `-G30`, los individuos con más profundidad tienden a tener más F_ROH.

### 6. Caso para discutir: un ROH compartido en Madre de Dios

Dos de los cinco ROH más largos están en el mismo lugar (chr9: 91,88–92,40 Mb), en dos individuos de Madre de Dios, y empiezan exactamente en el mismo SNP. ¿Qué está pasando?

**6.1 ¿Quiénes tienen un ROH en esa región?**

```bash
cd ~/Day03_ROH/Resultados
awk '$4 <= 92000000 && $5 >= 92000000 {print $2}' output_roh_clean.txt | sort \
  | join - <(sort ../Data/popmap.txt) | cut -d' ' -f2 | sort | uniq -c
```

**6.2 ¿Cuánta diversidad hay ahí, comparada con el resto del cromosoma?** Contamos los sitios polimórficos dentro de cada población (`-c 1:minor`: al menos una copia del alelo menos frecuente) en la región y en todo el cromosoma:

```bash
cd ~/Day03_ROH/Resultados
REG=NC_046162.1:91879283-92452624
for p in santiago brasil argentina madrededios; do
  awk -v p=$p '$2 == p {print $1}' ../Data/popmap.txt > $p.txt
  r=$(bcftools view -r $REG -S $p.txt -c 1:minor -H ../Data/dataset_taller_chr9.vcf.gz 2>/dev/null | wc -l)
  g=$(bcftools view -S $p.txt -c 1:minor -H ../Data/dataset_taller_chr9.vcf.gz 2>/dev/null | wc -l)
  echo -e "$p\tregión: $r\tesperado por 573 kb: $(( g * 573 / 96700 ))"
done
```

Deberían ver dos cosas. La región tiene menos diversidad que lo esperado **en todas** las poblaciones (es una región con muchos genes, donde la selección de fondo reduce la diversidad). Y en Madre de Dios casi no tiene variación: un haplotipo está casi fijo.

**6.3 ¿Es una región excepcional?** Antes de hablar de selección, hay que preguntarse si esto es raro **dentro de Madre de Dios**. Comparamos la diversidad de Madre de Dios con la de las otras tres poblaciones en ventanas de 500 kb, a lo largo de todo el cromosoma:

```bash
cd ~/Day03_ROH/Resultados
for p in santiago brasil argentina madrededios; do
  bcftools view -S $p.txt -c 1:minor -H ../Data/dataset_taller_chr9.vcf.gz 2>/dev/null | cut -f2 \
    | awk -v p=$p '{n[int($1/500000)]++} END {for (w in n) print p, w, n[w]}'
done > poli_ventanas.txt

# Columnas: inicio de la ventana (Mb), polimórficos en Madre de Dios, razón MdD / promedio de las otras tres
awk '{c[$1","$2] = $3; w[$2] = 1}
     END {for (i in w) {o = (c["santiago,"i] + c["brasil,"i] + c["argentina,"i]) / 3
          if (o > 100) printf "%.1f\t%d\t%.3f\n", i * 0.5, c["madrededios,"i], c["madrededios,"i] / o}}' \
  poli_ventanas.txt | sort -k3,3g | head -15
```

A lo largo del cromosoma, la razón típica ronda 0,9. ¿En qué lugar aparece la ventana de 91,5 Mb? ¿Es la única con tan poca diversidad?

**Preguntas** (piénsenlas antes de abrir la respuesta):

**1. Si la región de 92 Mb fuera la única ventana con diversidad casi nula, ¿qué proceso sugeriría? ¿Y si hay varias ventanas igual de bajas repartidas por el cromosoma?**

<details>
<summary><b>Ver respuesta</b></summary>

Una sola ventana extrema apunta a algo **local**: un barrido selectivo, o un rasgo propio de esa región (baja recombinación, selección de fondo, un problema de mapeo).

Varias ventanas igual de bajas, repartidas al azar, apuntan a un proceso que actúa sobre **todo el genoma**: la deriva. La demografía afecta a todas las regiones por igual, y por azar algunas quedan casi fijas. La selección, en cambio, deja huellas en lugares específicos.

</details>

**2. ¿Qué historia demográfica de Madre de Dios haría que varias regiones, al azar, queden casi fijas?**

<details>
<summary><b>Ver respuesta</b></summary>

Un tamaño efectivo pequeño: una fundación con pocos individuos, un cuello de botella fuerte o un aislamiento prolongado. Es lo que vieron con la Pame: la deriva mueve las frecuencias con varianza pq/2Ne, así que con Ne chico las frecuencias saltan mucho por generación y algunas regiones llegan a fijarse solo por azar. Además, con pocos fundadores, muchas regiones parten con pocos haplotipos distintos.

</details>

**3. ¿Por qué una región llamativa no basta para afirmar que hubo selección? ¿Qué necesitaríamos para decir que es "más extrema de lo esperado"?**

<details>
<summary><b>Ver respuesta</b></summary>

Porque en una población fundadora la deriva **también** produce regiones extremas. Que una región sea la más baja del cromosoma no dice si es más baja de lo que la deriva sola podría producir.

Necesitamos dos cosas. Primero, la distribución esperada sin selección para **esta** población, con su historia demográfica: eso se obtiene simulando datos neutrales con la demografía estimada (Día 4 con fastsimcoal2, y el umbral en el Día 5). Segundo, descartar lo que no es selección: aquí la región tiene poca diversidad en **todas** las poblaciones, lo que apunta a selección de fondo en una zona con muchos genes, no a una adaptación propia de Madre de Dios.

</details>

## Parte 2: Carga genética

### 7. Antes de empezar

Si vienen de la Parte 1 en la misma sesión, solo verifiquen. Si abrieron una sesión nueva, repitan el paso 1 (pedir recursos y activar el ambiente) y luego:

```bash
cd ~/Day03_ROH/Resultados
S=/home/courses/student26/bin_taller/scripts
[ -s output_roh_clean.txt ] && echo "OK: ROH listos" || echo "FALTA output_roh_clean.txt: corran la Parte 1 en esta carpeta"
```

La Parte 2 usa los ROH de la Parte 1. Si falta `output_roh_clean.txt`, los cruces con bedtools **no fallan**: entregan 0, y uno podría creer que ninguna mutación cae en un ROH.

### 8. ¿Qué es la carga genética?

La **carga genética** es la reducción del fitness medio de una población respecto del genotipo óptimo, causada por la acumulación de alelos deletéreos (Muller 1950; Crow 1958). La mayoría de las mutaciones nuevas que alteran una proteína son levemente deletéreas y, muchas, recesivas. Eso permite separar dos componentes:

- **Carga enmascarada** (o potencial): alelos deletéreos en **heterocigosis**. Si son recesivos, casi no se expresan hoy, pero son un riesgo si aumenta la endogamia.
- **Carga realizada** (o expresada): alelos deletéreos en **homocigosis**. Reducen el fitness ahora.

La demografía cambia el balance entre ambas:

- En una población pequeña o que pasó por un cuello de botella, la **deriva** puede aumentar la frecuencia de algunos alelos deletéreos, e incluso fijarlos.
- La **endogamia** convierte carga enmascarada en realizada: un ROH es un tramo donde las dos copias vienen del mismo ancestro, así que un alelo deletéreo que estaba en una copia ahora está en las dos.
- Al quedar expuestos en homocigosis, esos alelos quedan a la vista de la **selección**, que puede eliminarlos. Esto se llama **purga**.

No podemos medir fitness desde el genoma. Lo que hacemos es usar un **proxy**: contar, en cada individuo, los alelos que *predecimos* deletéreos, separando heterocigotos (enmascarada) de homocigotos (realizada), y ver cuántos de esos homocigotos caen dentro de ROH. Para predecir qué variante es deletérea usamos SnpEff.

### 9. ¿Cómo predice SnpEff el efecto de una variante?

SnpEff no "descubre" genes ni codones. Usa una base de datos construida a partir de dos archivos del genoma de referencia:

1. La **secuencia** (FASTA).
2. La **anotación** (GFF o GTF), que dice dónde está cada gen, transcrito, exón y CDS (la parte que codifica proteína), en qué hebra y con qué fase.

**¿Cómo sabe dónde empieza y termina un codón?** Por la anotación. El CDS de cada transcrito indica la coordenada del primer nucleótido codificante (el del codón de inicio, ATG) y la del último (el codón de término). SnpEff une los exones del transcrito en orden, saltándose los intrones, y desde el primer nucleótido codificante cuenta de a tres. La columna *phase* del GFF dice cuántas bases hay que saltar al comienzo de un exón para llegar al primer codón completo, porque un codón puede quedar partido entre dos exones. Si el gen está en la hebra negativa, trabaja con la secuencia reversa complementaria.

Para cada variante, SnpEff:

1. Busca qué transcritos se sobreponen a esa posición.
2. Si cae dentro de un CDS, calcula en qué codón y en qué posición del codón queda. Arma el codón con el alelo de referencia y con el alternativo, y traduce ambos con el código genético.
3. Clasifica el resultado:

| Impacto | Ejemplos | Interpretación |
|---|---|---|
| **HIGH** | aparece un codón de término (*stop gained*), se pierde el de término o el de inicio, se corre el marco de lectura (*frameshift*), se alteran los 2 pb del sitio de *splicing* | probablemente rompe el gen |
| **MODERATE** | cambio de aminoácido (*missense*), inserción o deleción que no corre el marco | puede alterar la función |
| **LOW** | sinónimas (el codón cambia pero el aminoácido no) | casi neutras: nuestro **control** |
| MODIFIER | intrones, UTR, a menos de 5 kb de un gen, regiones intergénicas | no las usamos |

4. Si la variante toca varios transcritos (por ejemplo, isoformas del mismo gen o genes que se sobreponen), entrega una anotación por cada uno, ordenadas de mayor a menor impacto.

**Dudas que suelen aparecer:**

- *¿Y si la anotación está mal?* Todo depende de ella. Si un transcrito no tiene codón de inicio anotado, SnpEff lo avisa (`WARNING_TRANSCRIPT_NO_START_CODON`): el marco de lectura es incierto y la predicción también. En especies no modelo, la anotación suele ser automática y tiene errores.
- *¿HIGH significa que la mutación es dañina?* Es una predicción según el tipo de cambio, no una medida de efecto. Muchas *missense* (MODERATE) son inocuas, y un codón de término cerca del final de la proteína puede no afectarla.
- *¿Sabe SnpEff cuál alelo es el ancestral?* No. Anota el alelo alternativo frente al de la referencia. La referencia es un individuo real, con sus propios alelos derivados y deletéreos. Entonces "homocigoto 1/1" significa homocigoto para el alelo no-referencia, no necesariamente para la mutación nueva. Volveremos a esto al interpretar.

### 10. Mirar la anotación

La anotación se guarda en el campo `ANN` del VCF. Miremos una variante HIGH:

```bash
cd ~/Day03_ROH/Resultados
bcftools view -H ../Data/dataset_taller_chr9.ann.vcf.gz | grep "|HIGH|" | head -1 | cut -f1-5,8 | tr ';' '\n' | grep ANN | cut -c1-300
```

Deberían ver algo así (es una salida, **no la copien en la terminal**):

> [!NOTE]
> ```text
> ANN=G|splice_donor_variant&intron_variant|HIGH|exon-XM_032912646.1-1|GENE_exon-XM_032912646.1-1|transcript|rna-XM_032912646.1|protein_coding|9/41|c.848+2T>C||||||,G|non_coding_transcript_variant|MODIFIER|Tsc2|gene-Tsc2|transcript|XM_032912646.1|protein_coding||||||||WARNING_TRANSCRIPT_NO_START_CODON
> ```

`ANN` trae varios campos separados por `|`:

| Campo | En el ejemplo | Significado |
|---|---|---|
| 1 | `G` | alelo alternativo |
| 2 | `splice_donor_variant&intron_variant` | tipo de efecto |
| 3 | `HIGH` | **impacto** (el que usaremos) |
| 4 | `exon-XM_032912646.1-1` | nombre del gen |
| 7 | `rna-XM_032912646.1` | transcrito |
| 9 | `9/41` | intrón 9 de 41 |
| 10 | `c.848+2T>C` | cambio en la secuencia codificante: 2 bases después del nucleótido 848, en el intrón |

Tres cosas que este ejemplo enseña:

- **Hay dos anotaciones separadas por una coma**, una por transcrito. La primera es la de mayor impacto. En adelante tomaremos solo la primera.
- **El nombre del gen salió como `exon-XM_032912646.1-1`, no como `Tsc2`.** El gen real aparece en la segunda anotación. La base de datos se construyó desde el GFF de NCBI y, en algunos transcritos, SnpEff no logra enlazar el exón con su gen. Si quieren saber qué genes están afectados (por ejemplo, para un análisis de GO), usen el transcrito (`XM_…`) y no el campo del gen.
- **`WARNING_TRANSCRIPT_NO_START_CODON`**: el modelo de ese transcrito no tiene codón de inicio anotado. Es justamente el caso de "¿y si la anotación está mal?".

Contemos cuántas variantes hay de cada impacto:

```bash
cd ~/Day03_ROH/Resultados
bcftools query -f '%INFO/ANN\n' ../Data/dataset_taller_chr9.ann.vcf.gz | cut -d'|' -f3 | sort | uniq -c
```

> [!NOTE]
> ```text
>     110 HIGH
>    6491 LOW
>    3846 MODERATE
>  712242 MODIFIER
> ```

El 98,6 % de las variantes son MODIFIER: la mayor parte del genoma no codifica proteínas, así que la mayoría de las mutaciones cae en intrones o entre genes. ¿Y por qué hay muchas menos HIGH que LOW? Porque la **selección purificadora** elimina la mayoría de las mutaciones que rompen genes: las pocas que vemos son las que lograron mantenerse.

### 11. Contar a mano, en un individuo

Antes de usar un script, contemos para **un individuo** paso a paso. Elijan uno de Santiago:

```bash
cd ~/Day03_ROH/Resultados
IND=$(awk '$2 == "santiago" {print $1; exit}' ../Data/popmap.txt)
echo "Individuo: $IND"
```

**11.1 Genotipo e impacto de cada variante.** Extraemos, para ese individuo, la posición, el impacto (de la primera anotación) y el genotipo:

```bash
cd ~/Day03_ROH/Resultados
bcftools query -s $IND -f '%POS\t%INFO/ANN\t[%GT]\n' ../Data/dataset_taller_chr9.ann.vcf.gz \
  | awk -v OFS='\t' '{split($2, a, "|"); print $1, a[3], $3}' > ${IND}_impacto_gt.tsv

# Un head simple mostraría solo MODIFIER (son el 98,6 %). Miremos las que nos interesan:
grep -v MODIFIER ${IND}_impacto_gt.tsv | head
```

> [!NOTE]
> ```text
> 111024  MODERATE        0/1
> 111079  MODERATE        0/1
> 111098  LOW     0/1
> ...
> ```

¿Qué hace el `awk`? `split($2, a, "|")` corta el campo `ANN` en sus partes separadas por `|` y guarda cada parte en `a`; `a[3]` es el tercer campo, el impacto de la primera anotación.

**11.2 Contar heterocigotos y homocigotos alternativos por impacto:**

```bash
cd ~/Day03_ROH/Resultados
awk '$2 ~ /HIGH|MODERATE|LOW/ {
       if ($3 == "0/1" || $3 == "0|1" || $3 == "1|0") het[$2]++
       if ($3 == "1/1" || $3 == "1|1") hom[$2]++ }
     END { for (i in het) print i, "het=" het[i], "hom=" hom[i] }' ${IND}_impacto_gt.tsv
```

Los genotipos pueden venir sin fase (`0/1`) o con fase (`0|1`, `1|0`); por eso revisamos las tres formas.

**11.3 ¿Cuántos de esos homocigotos caen dentro de un ROH?** Convertimos ambas cosas a formato BED y las cruzamos con `bedtools`:

```bash
cd ~/Day03_ROH/Resultados
# Homocigotos deletéreos (HIGH + MODERATE) y sinónimos (LOW) del individuo
awk -v OFS='\t' '($3 == "1/1" || $3 == "1|1") && ($2 == "HIGH" || $2 == "MODERATE") {print "NC_046162.1", $1-1, $1}' ${IND}_impacto_gt.tsv > ${IND}_hom_del.bed
awk -v OFS='\t' '($3 == "1/1" || $3 == "1|1") && $2 == "LOW" {print "NC_046162.1", $1-1, $1}' ${IND}_impacto_gt.tsv > ${IND}_hom_low.bed

# ROH del individuo
awk -v s=$IND -v OFS='\t' '$2 == s {print $3, $4-1, $5}' output_roh_clean.txt > ${IND}_roh.bed

echo "Deletéreas homocigotas: $(wc -l < ${IND}_hom_del.bed) | dentro de ROH: $(bedtools intersect -u -a ${IND}_hom_del.bed -b ${IND}_roh.bed | wc -l)"
echo "Sinónimas homocigotas:  $(wc -l < ${IND}_hom_low.bed) | dentro de ROH: $(bedtools intersect -u -a ${IND}_hom_low.bed -b ${IND}_roh.bed | wc -l)"
```

> Recuerden: el formato BED cuenta desde 0 y el VCF desde 1. Por eso restamos 1 a la posición de inicio.

¿La **fracción** dentro de ROH es mayor para las deletéreas que para las sinónimas? Comparar fracciones es clave: si el individuo tiene mucho ROH, cualquier variante homocigota tiene más chance de caer dentro, sea deletérea o no. Las sinónimas son el control.

**¿Qué esperamos?** Los alelos deletéreos suelen ser **raros**. Un individuo casi nunca es homocigoto para un alelo raro por azar; la forma más común de serlo es heredar la misma copia de un ancestro común, es decir, dentro de un ROH. Por eso la hipótesis es que **las deletéreas homocigotas se concentran dentro de los ROH** más que las sinónimas (Szpiech et al. 2013). Si encontramos lo contrario, hay que pensar en otras explicaciones (ver las preguntas del paso 13).

### 12. Lo mismo para todos los individuos (script)

Lo que hicimos en el paso 11 para un individuo, el script `contar_carga.py` lo hace para los 26 de una vez. Ábranlo con `cat $S/contar_carga.py`: hace exactamente los mismos pasos (lee el impacto y el genotipo, y revisa si cada homocigoto cae dentro de un ROH del mismo individuo).

```bash
cd ~/Day03_ROH/Resultados
python $S/contar_carga.py ../Data/dataset_taller_chr9.ann.vcf.gz output_roh_clean.txt ../Data/popmap.txt > carga_por_individuo.tsv
head carga_por_individuo.tsv

# Comprueben que su individuo da lo mismo que en el paso 11
grep $IND carga_por_individuo.tsv
```

Para comparar con el paso 11: las "deletéreas homocigotas" de allá son la suma de `hom` de HIGH y MODERATE, y las "dentro de ROH" son la suma de `hom_en_ROH` de HIGH y MODERATE. Por ejemplo:

> [!NOTE]
> ```text
> Sample               Pop       Impacto   het   hom  hom_en_ROH  largo_ROH_Mb
> BT177-S01-002R0038   santiago  HIGH       31    12     1        12.09
> BT177-S01-002R0038   santiago  MODERATE  993   519   108        12.09
> BT177-S01-002R0038   santiago  LOW      1663  1156   323        12.09
> ```

12 + 519 = 531 deletéreas homocigotas, de las cuales 1 + 108 = 109 están dentro de ROH (21 %). De las 1.156 sinónimas homocigotas, 323 están dentro de ROH (28 %). Si el script y el cálculo a mano no coinciden, algo cambió entre los dos (por ejemplo, el archivo de ROH).

### 13. Comparar poblaciones

Usamos **razones** y no conteos absolutos: si un individuo tiene más variantes en total (por cobertura o por diversidad), los conteos crecen en todas las clases, pero la razón (HIGH + MODERATE) / LOW no.

- **Carga realizada relativa** = homocigotos (HIGH + MODERATE) / homocigotos LOW
- **Carga enmascarada relativa** = heterocigotos (HIGH + MODERATE) / heterocigotos LOW

```bash
cd ~/Day03_ROH/Resultados
cat <<'EOL' > plot_carga.R
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(readr); library(tidyr) })
options(bitmapType = "cairo")
d <- read_tsv("carga_por_individuo.tsv", show_col_types = FALSE)

# Una fila por individuo, con las razones de carga
r <- d %>% select(Sample, Pop, Impacto, hom, hom_en_ROH, het) %>%
  pivot_wider(names_from = Impacto, values_from = c(hom, hom_en_ROH, het)) %>%
  mutate(realizada       = (hom_HIGH + hom_MODERATE) / hom_LOW,
         enmascarada     = (het_HIGH + het_MODERATE) / het_LOW,
         frac_en_ROH_del = (hom_en_ROH_HIGH + hom_en_ROH_MODERATE) / pmax(hom_HIGH + hom_MODERATE, 1),
         frac_en_ROH_sin = hom_en_ROH_LOW / pmax(hom_LOW, 1))

# Los puntos se separan igual que las cajas (position_jitterdodge) y se ocultan
# los atípicos de la caja para que no salgan dos veces
caja   <- geom_boxplot(alpha = 0.7, outlier.shape = NA)
puntos <- geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75), size = 1.5)

p1 <- r %>% pivot_longer(c(realizada, enmascarada), names_to = "Carga", values_to = "razon") %>%
  ggplot(aes(Pop, razon, fill = Carga)) + caja + puntos +
  labs(y = "(HIGH + MODERATE) / LOW", x = NULL, title = "Carga genética relativa por población") +
  theme_minimal(base_size = 13)
ggsave("Carga_por_poblacion.png", p1, width = 9, height = 5, bg = "white")

p2 <- r %>% pivot_longer(c(frac_en_ROH_del, frac_en_ROH_sin), names_to = "Tipo", values_to = "frac") %>%
  mutate(Tipo = ifelse(Tipo == "frac_en_ROH_del", "Deletéreas (HIGH+MODERATE)", "Sinónimas (LOW)")) %>%
  ggplot(aes(Pop, frac, fill = Tipo)) + caja + puntos +
  labs(y = "Fracción de homocigotos dentro de ROH", x = NULL,
       title = "¿Las deletéreas homocigotas se concentran en los ROH?") +
  theme_minimal(base_size = 13)
ggsave("Carga_en_ROH.png", p2, width = 9, height = 5, bg = "white")

# Tabla resumen por población
print(r %>% group_by(Pop) %>%
        summarise(across(c(realizada, enmascarada, frac_en_ROH_del, frac_en_ROH_sin), ~ round(mean(.), 3))))
EOL
Rscript plot_carga.R
```

**Preguntas** (piénsenlas antes de abrir la respuesta):

**1. ¿Santiago tiene más carga realizada que Brasil? ¿Y más enmascarada?**

<details>
<summary><b>Ver respuesta</b></summary>

La respuesta está en su figura y su tabla. Para interpretarla: la carga **realizada** (deletéreas en homocigosis) sube cuando la deriva y el parentesco exponen alelos deletéreos en homocigosis, como tras un cuello de botella. La **enmascarada** (en heterocigosis) es la reserva que aún no se expresa; la deriva y la purga la reducen. Una población con una historia de cuello de botella más fuerte debería tener más realizada y menos enmascarada.

Con 7 individuos y un cromosoma, miren si las cajas se superponen: si se superponen mucho, la diferencia puede ser ruido. La comparación no está confundida por la cobertura, porque Santiago y Brasil tienen profundidades parecidas.

</details>

**2. En todas las poblaciones, la razón enmascarada es mayor que la realizada. ¿Por qué?**

<details>
<summary><b>Ver respuesta</b></summary>

Porque los alelos deletéreos son **raros**, y un alelo raro casi siempre aparece en heterocigosis. Con equilibrio de Hardy-Weinberg, si q es la frecuencia del alelo deletéreo:

- probabilidad de ser homocigoto: **q²**
- probabilidad de ser heterocigoto: **2pq** (p = 1 − q)

Con q = 0,05: q² = 0,0025 y 2pq = 0,095. Un individuo tiene unas 38 veces más chance de portar el alelo en heterocigosis que en homocigosis. Por eso la mayor parte de la carga está enmascarada.

</details>

**3. Dentro de cada población, ¿la fracción de homocigotos dentro de ROH es mayor para las deletéreas que para las sinónimas, como esperábamos en el paso 11? Si es menor, piensen en dos explicaciones:**
  - **Purga:** los individuos con deletéreas homocigotas dentro de ROH tienen menor fitness y dejan menos descendencia, así que esas combinaciones se eliminan.
  - **El alelo alternativo no siempre es el derivado:** si el individuo de referencia llevaba la mutación nueva, el alelo "alternativo" es el ancestral y común, y se encuentra en homocigosis también fuera de los ROH.

<details>
<summary><b>Ver respuesta</b></summary>

Si es mayor, calza con lo esperado: un alelo deletéreo raro casi solo puede estar en homocigosis si se heredó dos veces del mismo ancestro, es decir, dentro de un ROH (Szpiech et al. 2013).

Si es menor o igual, las dos explicaciones de arriba son las principales, y se distinguen así: la purga es biología (necesita tiempo y deletéreas de efecto fuerte); el problema del alelo alternativo es metodológico y se corrige polarizando con un grupo externo. Hay una tercera, propia de estos datos: con 3–6× los genotipos son inciertos (sección 2), y eso agrega ruido a los dos tipos de variantes. Con un cromosoma y pocos individuos, una diferencia chica no permite concluir nada.

</details>

**4. ¿Qué pasa con el individuo que tenía un F_ROH muy alto en la Parte 1? ¿Se sale también aquí?**

<details>
<summary><b>Ver respuesta</b></summary>

Si su F_ROH alto es endogamia real, debería tener también **más carga realizada**: más genoma en ROH significa más sitios donde un alelo deletéreo puede quedar en homocigosis. Si su F_ROH alto viene de un artefacto de cobertura, el patrón puede no repetirse, y su profundidad (sección 5) será distinta de la del resto. Que dos análisis independientes del mismo individuo coincidan es evidencia de que el patrón es real.

</details>

### 14. Cuidados al interpretar

- **El alelo alternativo no es necesariamente el derivado.** En un análisis real se polariza con un grupo externo (por ejemplo, *R. norvegicus*) para saber cuál alelo es la mutación nueva. Aquí usamos el alternativo como aproximación, y por eso comparamos razones entre individuos y no valores absolutos.
- **SnpEff predice, no mide.** Un HIGH es una predicción a partir de la secuencia y de la anotación, no una medición de fitness. Si la anotación está mal, la predicción también.
- **Baja cobertura:** los heterocigotos perdidos se leen como homocigotos y pueden **inflar** la carga realizada; los heterocigotos agregados por el prior empujan en sentido contrario (sección 2). Comparen poblaciones con coberturas parecidas.
- **Un solo cromosoma y pocos individuos:** con un cromosoma y 5 a 7 individuos por población, las diferencias pueden deberse a pocas regiones o a un individuo. No hacemos pruebas estadísticas aquí; con sus datos, usen el genoma completo.

**Referencias:** Muller 1950 (*Am J Hum Genet*); Crow 1958 (*Hum Biol*); Ceballos et al. 2018 (*Nat Rev Genet*); Szpiech et al. 2013 (*AJHG*); Jensen-Seaman et al. 2004 (*Genome Res*); Bertorelle et al. 2022 (*Nat Rev Genet*); Narasimhan et al. 2016 (*Bioinformatics*, bcftools roh); Cingolani et al. 2012 (*Fly*, SnpEff).
