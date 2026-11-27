# Runs of Homozygosity (ROH) y carga genética

**Día 3 (tarde) · Modelo de estudio:** *Rattus rattus*, cromosoma 9, 4 poblaciones (Santiago, Brasil, Argentina, Madre de Dios)

**Objetivos:**
1. Inferir la historia demográfica reciente (cuellos de botella frente a estabilidad) calculando segmentos de homocigosis continuos en el genoma.
2. Usar la anotación funcional (SnpEff) para estimar la **carga genética** y preguntar: ¿las variantes deletéreas en homocigosis se concentran dentro de los ROH?

 ---

## ¿Qué es un ROH?

Un ROH (*Run of Homozygosity*) es un tramo largo de ADN donde las dos copias del cromosoma son idénticas.

**¿Por qué ocurre?** Porque el individuo heredó el mismo segmento cromosómico de su padre y de su madre, quienes a su vez lo heredaron de un **ancestro común reciente**.

- **ROH cortos y fragmentados:** indican ancestros comunes muy antiguos (la recombinación ha tenido tiempo de romper los bloques). Típicos de poblaciones grandes y diversas.
- **ROH largos:** indican endogamia reciente o cuellos de botella severos (efecto fundador). Típicos de invasiones recientes o aislamiento.

### ¿Cuánto tiempo representa un ROH?

Si el ancestro común vivió hace g generaciones, el segmento pasó por 2g meiosis (g por el lado del padre y g por el de la madre). En cada meiosis, la recombinación lo puede cortar, así que su largo esperado es:

```latex
L \approx \frac{1}{2g}\ \text{Morgans}
```

Con una tasa de recombinación de ~0,6 cM/Mb en rata:

| Largo del ROH | Ancestro común hace… | A 2 generaciones por año |
|---|---|---|
| > 300 kb | < ~280 generaciones | < ~140 años |
| 150–300 kb | ~280–560 generaciones | ~140–280 años |
| < 150 kb | > ~560 generaciones | > ~280 años |

Es un **valor esperado**: la distribución real es muy amplia. Aun así, da una idea: los ROH largos hablan de endogamia **posterior** a la llegada de la rata a Sudamérica (~500 años), y los cortos, de la población ancestral. Por eso usamos los cortes de 150 y 300 kb en los gráficos.

## 1. Configuración del entorno

Primero solicitamos un nodo de cómputo (si no estamos ya en uno) y activamos el ambiente del curso:

```bash
# 1. Solicitar recursos (si ya tienen una sesión activa, salten este paso)
srun -p labs --pty --mem=2G -n 1 -c 1 --time=02:00:00 /bin/bash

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

## 2. Preparación de datos

Creamos una carpeta exclusiva para este análisis y enlazamos los datos del cromosoma 9:

```bash
# 1. Crear directorio de trabajo
mkdir -p ~/Day03_ROH/Resultados
cd ~/Day03_ROH

# 2. Enlazar los datos del instructor (solo lectura)
ln -s /home/courses/student26/Day03_ROH/Data Data
cd Resultados

# 3. Verificar
ls -l ../Data
```

Deberían ver:
- `dataset_taller_chr9.vcf.gz`: variantes de 26 individuos en el cromosoma 9.
- `dataset_taller_chr9.ann.vcf.gz`: las mismas variantes, anotadas con SnpEff (parte 2).
- `popmap.txt`: a qué población pertenece cada individuo.

Miremos rápido el VCF:

```bash
bcftools query -l ../Data/dataset_taller_chr9.vcf.gz | head        # nombres de los individuos
bcftools view -H ../Data/dataset_taller_chr9.vcf.gz | wc -l         # número de SNPs
cut -f2 ../Data/popmap.txt | sort | uniq -c                          # individuos por población
```

## Parte 1: ROH

### 3. Ejecución de bcftools roh

Calcularemos los bloques de homocigosis usando un **Modelo Oculto de Markov (HMM)**. El modelo recorre el cromosoma y, en cada sitio, decide si el individuo está en un tramo "autocigoto" (ambas copias del mismo ancestro, es decir, un ROH) o "no autocigoto". Para decidir usa los genotipos y las frecuencias alélicas de la población: un homocigoto para un alelo común aporta poca evidencia de ROH, uno para un alelo raro aporta mucha.

```bash
# -G30: usar los genotipos (GT) asumiendo una calidad Phred de 30
# -e -: estimar las frecuencias alélicas a partir de las mismas muestras
# --ignore-homref: ignorar los homocigotos para el alelo de referencia (vital para cobertura 1x-5x)
bcftools roh -G30 -e - --ignore-homref -o output_roh_raw.txt ../Data/dataset_taller_chr9.vcf.gz
```

¿Por qué `--ignore-homref`? Con baja cobertura, muchos sitios aparecen como homocigotos para la referencia simplemente porque no hubo lecturas del otro alelo. Ignorarlos evita que el modelo "vea" homocigosis donde solo hay falta de datos.

La salida mezcla dos tipos de líneas: `ST` (el estado de cada sitio) y `RG` (las regiones). Nos quedamos con las regiones:

```bash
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
awk '{n[$2]++; if ($6 > max[$2]) max[$2] = $6} END {for (s in n) print s, n[s], max[s]}' output_roh_clean.txt | sort -k2,2nr | head
```

> ⚠️ **Ojo con la baja cobertura.** A 1–5× se pierden heterocigotos (se leen como homocigotos), y eso **infla** los ROH. Si sus datos son de baja cobertura, comparen poblaciones con coberturas similares o usen métodos basados en verosimilitudes de genotipo.

### 4. Visualización: barras apiladas y dispersión

Generaremos un gráfico de barras apiladas que clasifica la endogamia en tres categorías de tamaño, usando los cortes de la tabla del inicio:

- Corto (< 150 kb)
- Medio (150–300 kb)
- Largo (> 300 kb)

#### 4.1 Crear el script de R

Copien y peguen el siguiente bloque completo en la terminal para generar el archivo `plot_roh_stacked.R`:

```bash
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
    Length < 150000  ~ "1. Corto (<150 kb)",
    Length < 300000  ~ "2. Medio (150-300 kb)",
    TRUE             ~ "3. Largo (>300 kb)"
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
  scale_fill_manual(values = c("1. Corto (<150 kb)"    = "#3498db",
                               "2. Medio (150-300 kb)" = "#f1c40f",
                               "3. Largo (>300 kb)"    = "#e74c3c")) +

  labs(title = "Estructura de la endogamia (ROH)",
       subtitle = "Rojo (>300 kb) indica endogamia reciente o cuello de botella",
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

# 3. Gráfico de dispersión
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
Rscript plot_roh_stacked.R
Rscript plot_roh.R
```

Descarguen o abran las imágenes en VS Code.

**Preguntas:**
- ¿Qué población acumula más ROH largos (rojos)? ¿Es coherente con un efecto fundador reciente?
- Brasil y Santiago tienen orígenes distintos. ¿Se diferencian en la dispersión?
- Si un individuo tiene muchos ROH cortos pero pocos largos, ¿qué dice eso de su historia?

### 5. F_ROH: la endogamia en un número

La fracción del genoma dentro de ROH (F_ROH) es un estimador directo del coeficiente de endogamia:

```latex
F_{ROH} = \frac{\sum \text{largo de los ROH}}{\text{largo del genoma analizado}}
```

```bash
LARGO=$(bcftools view -H ../Data/dataset_taller_chr9.vcf.gz | tail -1 | cut -f2)
echo "Largo analizado del chr9: $LARGO pb"
awk -v L=$LARGO '{s[$2] += $6} END {for (i in s) printf "%s\t%.4f\n", i, s[i]/L}' output_roh_clean.txt \
  | sort -k1,1 | join -t $'\t' - <(sort -k1,1 ../Data/popmap.txt) | sort -k3,3 -k2,2nr
```

¿Cuál es el F_ROH promedio de cada población?

## Parte 2: Carga genética

### 6. ¿Qué anota SnpEff?

SnpEff predice el efecto de cada variante sobre las proteínas, usando la anotación de genes del genoma de referencia. Cada variante recibe un **impacto**:

| Impacto | Ejemplos | Interpretación |
|---|---|---|
| **HIGH** | codón de término prematuro, cambio de marco de lectura, sitio de *splicing* | probablemente rompe el gen |
| **MODERATE** | cambio de aminoácido (*missense*) | puede alterar la función |
| **LOW** | sinónimas (sin cambio de aminoácido) | casi neutras: nuestro **control** |
| MODIFIER | intrones, regiones intergénicas | no las usamos |

La anotación se guarda en el campo `ANN` del VCF. Miremos una variante:

```bash
bcftools view -H ../Data/dataset_taller_chr9.ann.vcf.gz | grep "|HIGH|" | head -1 | cut -f1-5,8 | tr ';' '\n' | grep ANN | cut -c1-300
```

`ANN` trae varios campos separados por `|`: alelo, tipo de efecto, **impacto** (tercer campo), gen, etc. Si una variante afecta a varios transcritos, hay varias anotaciones separadas por comas; la primera es la de mayor efecto.

Contemos cuántas variantes hay de cada impacto:

```bash
bcftools query -f '%INFO/ANN\n' ../Data/dataset_taller_chr9.ann.vcf.gz | cut -d'|' -f3 | sort | uniq -c
```

¿Por qué hay muchas menos HIGH que LOW? Porque la **selección purificadora** elimina la mayoría de las mutaciones que rompen genes: las pocas que vemos son las que lograron mantenerse.

### 7. Carga enmascarada y carga realizada

- **Carga enmascarada:** alelos deletéreos en **heterocigosis**. Si son recesivos, no dañan hoy, pero son un riesgo si aumenta la endogamia.
- **Carga realizada:** alelos deletéreos en **homocigosis**. Reducen el fitness ahora.

Un cuello de botella convierte carga enmascarada en realizada, porque aumenta la homocigosis. Y como los ROH son tramos homocigotos **recientes**, la selección ha tenido poco tiempo para purgar lo que quedó adentro. Por eso esperamos que **las deletéreas homocigotas se concentren dentro de los ROH**.

### 8. Contar a mano, en un individuo

Antes de usar un script, contemos para **un individuo** paso a paso. Elijan uno de Santiago:

```bash
IND=$(awk '$2 == "santiago" {print $1; exit}' ../Data/popmap.txt)
echo "Individuo: $IND"
```

**8.1 Genotipo e impacto de cada variante.** Extraemos, para ese individuo, la posición, el impacto (primera anotación) y el genotipo:

```bash
bcftools query -s $IND -f '%POS\t%INFO/ANN\t[%GT]\n' ../Data/dataset_taller_chr9.ann.vcf.gz \
  | awk -v OFS='\t' '{split($2, a, "|"); print $1, a[3], $3}' > ${IND}_impacto_gt.tsv
head ${IND}_impacto_gt.tsv
```

**8.2 Contar heterocigotos y homocigotos alternativos por impacto:**

```bash
awk '$2 ~ /HIGH|MODERATE|LOW/ {
       if ($3 == "0/1" || $3 == "0|1" || $3 == "1|0") het[$2]++
       if ($3 == "1/1" || $3 == "1|1") hom[$2]++ }
     END { for (i in het) print i, "het=" het[i], "hom=" hom[i] }' ${IND}_impacto_gt.tsv
```

**8.3 ¿Cuántos de esos homocigotos caen dentro de un ROH?** Convertimos ambas cosas a formato BED y las cruzamos con `bedtools`:

```bash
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

### 9. Lo mismo para todos los individuos (script)

Lo que hicimos en el paso 8 para un individuo, el script `contar_carga.py` lo hace para los 26 de una vez. Ábranlo con `cat $S/contar_carga.py`: hace exactamente los mismos pasos (lee el impacto y el genotipo, y revisa si cada homocigoto cae dentro de un ROH del mismo individuo).

```bash
python $S/contar_carga.py ../Data/dataset_taller_chr9.ann.vcf.gz output_roh_clean.txt ../Data/popmap.txt > carga_por_individuo.tsv
head carga_por_individuo.tsv

# Comprueben que su individuo da lo mismo que en el paso 8
grep $IND carga_por_individuo.tsv
```

### 10. Comparar poblaciones

Usamos **razones** y no conteos absolutos: si un individuo tiene más variantes en total (por cobertura o por diversidad), los conteos crecen en todas las clases, pero la razón (HIGH + MODERATE) / LOW no.

```bash
cat <<'EOL' > plot_carga.R
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(readr); library(tidyr) })
options(bitmapType = "cairo")
d <- read_tsv("carga_por_individuo.tsv", show_col_types = FALSE)

r <- d %>% select(Sample, Pop, Impacto, hom, hom_en_ROH, het) %>%
  pivot_wider(names_from = Impacto, values_from = c(hom, hom_en_ROH, het)) %>%
  mutate(realizada       = (hom_HIGH + hom_MODERATE) / hom_LOW,
         enmascarada     = (het_HIGH + het_MODERATE) / het_LOW,
         frac_en_ROH_del = (hom_en_ROH_HIGH + hom_en_ROH_MODERATE) / pmax(hom_HIGH + hom_MODERATE, 1),
         frac_en_ROH_sin = hom_en_ROH_LOW / pmax(hom_LOW, 1))

p1 <- r %>% pivot_longer(c(realizada, enmascarada), names_to = "Carga", values_to = "razon") %>%
  ggplot(aes(Pop, razon, fill = Carga)) + geom_boxplot(alpha = 0.7) + geom_jitter(width = 0.1, size = 1.5) +
  labs(y = "(HIGH + MODERATE) / LOW", x = NULL, title = "Carga genética relativa por población") +
  theme_minimal(base_size = 13)
ggsave("Carga_por_poblacion.png", p1, width = 9, height = 5, bg = "white")

p2 <- r %>% pivot_longer(c(frac_en_ROH_del, frac_en_ROH_sin), names_to = "Tipo", values_to = "frac") %>%
  mutate(Tipo = ifelse(Tipo == "frac_en_ROH_del", "Deletéreas (HIGH+MODERATE)", "Sinónimas (LOW)")) %>%
  ggplot(aes(Pop, frac, fill = Tipo)) + geom_boxplot(alpha = 0.7) +
  labs(y = "Fracción de homocigotos dentro de ROH", x = NULL,
       title = "¿Las deletéreas homocigotas se concentran en los ROH?") +
  theme_minimal(base_size = 13)
ggsave("Carga_en_ROH.png", p2, width = 9, height = 5, bg = "white")

print(r %>% group_by(Pop) %>%
        summarise(across(c(realizada, enmascarada, frac_en_ROH_del, frac_en_ROH_sin), ~ round(mean(.), 3))))
EOL
Rscript plot_carga.R
```

**Preguntas:**
- ¿Santiago tiene más carga **realizada** que Brasil? ¿Y más **enmascarada**?
- Dentro de cada población, ¿la fracción de homocigotos dentro de ROH es mayor para las deletéreas que para las sinónimas?
- Si Santiago tuviera menos carga realizada que lo esperado para su cantidad de ROH, ¿qué proceso podría explicarlo? (pista: **purga**)

### 11. Cuidados al interpretar

- **El alelo alternativo no es necesariamente el derivado.** En un análisis real se polariza con un grupo externo (por ejemplo, *R. norvegicus*) para saber cuál alelo es la mutación nueva. Aquí usamos el alternativo como aproximación.
- **SnpEff predice, no mide.** Un HIGH es una predicción a partir de la secuencia, no una medición de fitness.
- **Baja cobertura:** los heterocigotos perdidos se leen como homocigotos e **inflan** la carga realizada, igual que inflan los ROH.
- **Un solo cromosoma:** con un cromosoma, las diferencias pueden deberse a pocas regiones. Con sus datos, usen el genoma completo.

**Referencias:** Ceballos et al. 2018 (*Nat Rev Genet*); Szpiech et al. 2013 (*AJHG*); Bertorelle et al. 2022 (*Nat Rev Genet*); Narasimhan et al. 2016 (*Bioinformatics*, bcftools roh); Cingolani et al. 2012 (*Fly*, SnpEff).
