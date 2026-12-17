# Práctico: Inferencia de Historia Demográfica con PSMC (*Pairwise Sequentially Markovian Coalescent*)

> **Actividad detectivesca (a ciegas):**  
> En este práctico trabajarás con dos genomas diploides reales de árboles del género ***Nothofagus*** —llamados `spA` y `spB`— pertenecientes a **dos subgéneros distintos** (*Nothofagus* y *Lophozonia*). **No se revelará cuál es cuál** hasta el final de la clase: primero reconstruirás sus curvas de tamaño efectivo poblacional ($N_e$) a través del tiempo y luego discutiremos qué historia biogeográfica y climática explica cada trayectoria.

---

## 1. Preparación y ejecución del análisis (en segundo plano con `sbatch`)

Como `psmc` realiza múltiples iteraciones matemáticas sobre millones de sitios del genoma, **lanzaremos el análisis primero mediante `sbatch`** para que corra en paralelo en un nodo de cómputo mientras revisamos la teoría y el flujo de trabajo completo.

> **¿Por qué usamos `sbatch` en vez de `srun`?**  
> Si se cierra tu terminal o se corta el Wi-Fi durante una sesión interactiva (`srun`), el proceso muere. Con `sbatch`, Slurm ejecuta el trabajo de forma independiente en el *back end* y guarda los resultados y registros automáticamente.

### Paso 1: Crear la carpeta de trabajo
```bash
mkdir -p ~/day03/psmc
cd ~/day03/psmc
```

### Paso 2: Crear el script `run_psmc.sh`
Este script realiza tres tareas en orden:
1. Activa el ambiente Conda compartido (`psmc`), que contiene `psmc` y `gnuplot`.
2. Corre `psmc` en **paralelo** para `spA` y `spB` (usando 2 CPUs y `-N10` iteraciones EM para que finalice en ~9–10 minutos).
3. Extrae las curvas con `psmc_plot.pl` y genera directamente el gráfico **`comparacion_AB.png`** con `gnuplot` (sin depender de `epstopdf` ni Ghostscript).

Copia y pega el siguiente bloque **completo** en tu terminal:

```bash
cat << 'EOF' > ~/day03/psmc/run_psmc.sh
#!/bin/bash
#SBATCH --job-name=psmc_clase
#SBATCH -p mi100
#SBATCH --reservation=mi100_genom
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:45:00
#SBATCH --output=psmc_%j.out
#SBATCH --error=psmc_%j.err

# 1. Activar ambiente Conda compartido
module load miniconda3
source $(conda info --base)/etc/profile.d/conda.sh
conda activate /home/courses/student23/.conda/envs/psmc

# 2. Correr PSMC en paralelo para ambas especies (~9-10 min con -N10)
psmc -N10 -t15 -r5 -p "4+25*2+4+6" -o spA.psmc /home/courses/student23/03psmc/spA.psmcfa &
psmc -N10 -t15 -r5 -p "4+25*2+4+6" -o spB.psmc /home/courses/student23/03psmc/spB.psmcfa &
wait

# 3. Extraer las tablas de tiempo y Ne (.0.txt y .1.txt) usando psmc_plot.pl
# Ajustado con tasa de mutación u = 1.5e-8 y tiempo generacional g = 25 años
/home/courses/student23/03psmc/psmc_plot.pl \
  -u 1.5e-8 \
  -g 25 \
  -R \
  -p comparacion_AB_data \
  spA.psmc spB.psmc

# 4. Generar el gráfico final en formato PNG usando gnuplot
cat << 'GPEOF' > plot_png.gp
set terminal pngcairo size 1200,800 enhanced font "Arial,12"
set output 'comparacion_AB.png'
set logscale x
set grid
set xlabel "Tiempo hacia el pasado en años (g=25, u=1.5e-08)"
set ylabel "Tamaño efectivo poblacional Ne (x10^4)"
set key top right
plot "comparacion_AB_data.0.txt" using 1:2 with steps lw 3 lc rgb "#4E8B8B" title "Especie A", \
     "comparacion_AB_data.1.txt" using 1:2 with steps lw 3 lc rgb "#D28C4E" title "Especie B"
GPEOF

gnuplot plot_png.gp
echo "PSMC y gráfico comparacion_AB.png finalizados correctamente."
EOF
```

### Paso 3: Enviar el trabajo a la cola de Slurm
Verifica que la primera línea del script sea `#!/bin/bash` y envíalo:

```bash
head -n 2 run_psmc.sh
sbatch run_psmc.sh
```
* **¿Qué deberías ver?** Un mensaje similar a `Submitted batch job 194XXXXX`.

### Paso 4: ¿Cómo monitorear el avance?
Mientras avanzamos en la explicación teórica (Secciones 2 y 3), puedes revisar el progreso de tu trabajo reemplazando `<JOBID>` por el número que te dio `sbatch`:

```bash
# Ver el estado del job en Slurm (R = RUNNING, PD = PENDING)
sacct -j <JOBID> --format=JobID,State,Elapsed,ExitCode

# Ver en qué iteración EM va cada especie (llegará hasta RD 10)
grep "^RD" spA.psmc | tail -n 1
grep "^RD" spB.psmc | tail -n 1
```

---

## 2. Flujo de trabajo completo: ¿De dónde salieron los archivos `.psmcfa`?

En una clase de 30 minutos no alcanzamos a correr todo el *pipeline* desde las lecturas crudas (tomaría varias horas por individuo). Por eso, para este práctico partimos desde el archivo **`.psmcfa`**. El siguiente esquema resume todo el recorrido previo que se realizó sobre los genomas de *Nothofagus*:

```text
 [1. Lecturas crudas: .fq.gz]
              │
              ▼  (Control de calidad y alineamiento al genoma de referencia)
 [2. Alineamientos: .bam]
              │
              ▼  (Marcar duplicados de PCR/ópticos con GATK MarkDuplicates)
 [3. Alineamientos limpios: .dedup.bam]
              │
              ▼  (Llamado de consenso diploide por individuo)
 [4. Secuencia consenso: .fasta]
              │
              ▼  (Enmascaramiento de regiones repetitivas con RepeatMasker -> 'N')
 [5. Genoma enmascarado: .fasta.masked]
              │
              ▼  (fq2psmcfa: compactación en ventanas de 100 pb)
 [6. Entrada de PSMC: .psmcfa]   <--- ¡AQUÍ EMPEZAMOS HOY!
              │
              ▼  (psmc: inferencia mediante Modelo Oculto de Markov / EM)
 [7. Salida de PSMC: .psmc]
              │
              ▼  (psmc_plot.pl + gnuplot: escalamiento con u y g)
 [8. Gráfico final: comparacion_AB.png]
```

### ¿Por qué es tan crítico el enmascaramiento doble en plantas (árboles)?

Los genomas de plantas leñosas como ***Nothofagus*** tienen una arquitectura mucho más compleja que los genomas de mamíferos. Antes de generar el `.psmcfa`, fue obligatorio aplicar **dos filtros de enmascaramiento**:

1. **Enmascaramiento de duplicados con GATK (`MarkDuplicates` sobre `.bam`):**
   * Durante la preparación de librerías de secuenciación (PCR), un mismo fragmento original de ADN puede copiarse múltiples veces.
   * Si no se marcan y excluyen esos duplicados, un error de secuenciación aleatorio se vería repetido muchas veces, engañando al algoritmo para que lo llame como un **sitio heterocigoto falso**.
2. **Enmascaramiento de zonas repetitivas con *RepeatMasker* (sobre `.fasta`):**
   * Los genomas vegetales están llenos de **elementos transponibles (retrotransposones), secuencias satélite y duplicaciones**.
   * Cuando lecturas cortas provienen de copias repetidas casi idénticas (parálogos), pueden alinearse por error en la misma posición del genoma de referencia. Esto crea una **falsa heterocigosidad inflada** (mezcla de dos regiones distintas del genoma que parecen dos alelos del mismo locus).
   * Como PSMC depende **exclusivamente** de la densidad real de heterocigotos para calcular la edad del ancestro común, las regiones repetitivas sin enmascarar producen **picos artificiales gigantes de $N_e$**.
   * Al reemplazar esas zonas con **`N`** (`N` = dato desconocido/enmascarado en el `.fasta.masked`), PSMC simplemente las ignora al calcular las probabilidades de emisión.

### ¿Qué contiene exactamente el archivo `.psmcfa`?
El script `fq2psmcfa` divide el `.fasta.masked` en ventanas no solapadas de **100 pares de bases (pb)** y resume cada ventana con un solo carácter:

| Símbolo en `.psmcfa` | Significado en la ventana de 100 pb | Interpretación en PSMC |
| :---: | :--- | :--- |
| **`T`** | **Homocigoto:** ambas copias cromosómicas son iguales | No hubo mutaciones en ese bloque (sin heterocigotos) |
| **`K`** | **Heterocigoto:** existe al menos 1 sitio donde ambas copias difieren | Hubo al menos una mutación desde el ancestro común |
| **`N`** | **Enmascarado / *Missing*:** baja cobertura o zona repetitiva | Ventana ignorada por el modelo |

---

## 3. La matemática e intuición detrás de PSMC

La genialidad de PSMC (Li & Durbin, 2011) es que **con un solo individuo diploide** (que posee una copia materna y una paterna de cada cromosoma) podemos inferir la historia de toda su población.

### El modelo visual (HMM: Modelo Oculto de Markov)

```text
  Pasado (TMRCA antiguo, muchos heterocigotos 'K')
   ▲                   ┌───────┐
   │                   │       │       <-- Saltos verticales =
   │                   │       │           recombinaciones ancestrales
   │  ┌────────────────┘       │
   │  │                        └──────────┐
   │  │   ... emisiones ...               │
   ▼  ▼  ▼  ▼  ▼  ▼  ▼  ▼  ▼  ▼  ▼  ▼  ▼  ▼
   ... T  T  K  T  T  T  K  K  K  K  T  K  T ...   <-- Secuencia .psmcfa (observación Y)
```

* **¿Qué observamos ($\mathbf{Y}$)?** La secuencia de letras `T` (homocigoto), `K` (heterocigoto) y `N` a lo largo del cromosoma.
* **¿Qué está oculto ($Z_n$)?** El **TMRCA** (*Time to the Most Recent Common Ancestor*, o tiempo de coalescencia) entre tus dos copias cromosómicas en cada posición.
* **Regla de oro biológica:**
  * **Pocas `K` (muchas `T`)** $\rightarrow$ las dos copias se separaron hace **poco tiempo** (TMRCA reciente).
  * **Muchas `K`** $\rightarrow$ las dos copias tuvieron mucho tiempo para acumular mutaciones (TMRCA antiguo).
* **¿Por qué hay saltos verticales?** Gracias a la **recombinación ancestral**, un cromosoma es un mosaico de bloques con distintas edades genealógicas.

### Los 3 parámetros libres que optimiza el algoritmo

PSMC busca los parámetros que maximizan la probabilidad de haber observado nuestra secuencia real:

$$\arg\max_{\theta, \rho, \lambda} \; p(\mathbf{Y} \mid \theta, \rho, \lambda)$$

1. **$\theta = 4N_0\mu$:** Tasa de mutación escalada poblacionalmente. Controla las **emisiones** ($b_k$): la probabilidad de ver un `K` vs. un `T` dado el tiempo oculto $k$.
2. **$\rho = 4N_0r$:** Tasa de recombinación escalada poblacionalmente. Controla, junto con $\lambda$, las **transiciones** ($A_{k,k'}$): la probabilidad de cambiar de tiempo de coalescencia al avanzar al siguiente bloque.
3. **$\lambda_k = N_k / N_0$:** El **tamaño efectivo poblacional relativo** en cada intervalo discreto de tiempo $k$. **Esta es la curva que graficamos al final.**

> **Conexión con los parámetros de nuestro comando `psmc`:**
> * **`-N10`**: Número de iteraciones del algoritmo **EM (*Expectation-Maximization*)** para resolver el $\arg\max$ (en investigaciones publicadas suele usarse `-N25`, pero `-N10` converge muy bien en ~9 min para fines docentes).
> * **`-t15`**: Límite máximo del tiempo de coalescencia (en unidades de $2N_0$).
> * **`-r5`**: Razón inicial $\theta/\rho$.
> * **`-p "4+25*2+4+6"`**: Define cómo se agrupan los 64 intervalos discretos de tiempo (el eje $Y$ oculto) en 28 parámetros libres $\lambda_k$ para evitar sobreajuste.

### Escalamiento a años reales (`psmc_plot.pl`)
El algoritmo trabaja en unidades matemáticas relativas. Para pasar a unidades biológicas usamos:
* **`-u 1.5e-8`**: Tasa de mutación por sitio por generación ($\mu$).
* **`-g 25`**: Tiempo generacional en años ($g$).

*(Cambiar `u` o `g` desplaza y estira la curva en los ejes, pero **nunca** cambia su forma relativa).*

---

## 4. Visualización e interpretación del gráfico final

Una vez que `sacct -j <JOBID>` muestre **`COMPLETED`** y **`ExitCode 0:0`**, revisa que el archivo **`comparacion_AB.png`** esté creado:

```bash
ls -lh comparacion_AB.png
cat psmc_*.out
```

### Cómo abrir la imagen
* **Si usas Visual Studio Code (VS Code):** Haz doble clic sobre `comparacion_AB.png` en el explorador de archivos de la izquierda.
* **Si usas terminal local:** Descárgalo a tu computador ejecutando esto en una terminal **fuera del servidor** *(reemplaza `studentXX` por tu usuario)*:
  ```bash
  scp -P 4603 studentXX@leftraru.nlhpc.cl:~/day03/psmc/comparacion_AB.png ./
  ```

---

## 5. Preguntas para la discusión en clase

Observa atentamente tu gráfico **`comparacion_AB.png`** (recuerda que el **tiempo hacia el pasado aumenta hacia la derecha** en escala logarítmica) y discute con tus compañeros:

1. **Tendencia demográfica (de derecha a izquierda, del pasado al presente):**  
   ¿En qué momento aproximado (en miles o cientos de miles de años) comienzan a divergir o cambiar drásticamente las curvas de `Especie A` y `Especie B`? ¿Cómo se relacionan esos cambios con los ciclos glaciares del **Pleistoceno**?
2. **Cuellos de botella vs. expansión:**  
   ¿Cuál de las dos especies mantiene un tamaño efectivo poblacional ($N_e$) más grande o más estable? ¿Cuál muestra una caída más pronunciada hacia el pasado reciente?
3. **Resolución y límites de PSMC:**  
   ¿Por qué los extremos de las curvas (tanto el pasado muy reciente $<10\text{--}20\text{ ka}$ como el pasado muy antiguo) deben interpretarse con cautela? *(Pista: piensa en cuántos eventos de coalescencia ocurren en cada extremo y en el ejemplo clásico del oso polar antiguo "Bruno").*
4. **Identificación a ciegas (*Nothofagus* vs. *Lophozonia*):**  
   Antes de revelar la respuesta: ¿qué características ecológicas (distribución latitudinal, tolerancia al frío, refugios glaciares costeros vs. andinos) esperarías que diferenciaran al subgénero *Nothofagus* del subgénero *Lophozonia*? ¿Cuál crees que es `Especie A` y cuál es `Especie B`?