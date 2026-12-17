# Día 3 — Taller práctico: de VCF crudo a diversidad y estructura genética en *Orestias*

Este taller sigue el camino completo de un set de datos RADseq de 60 peces (15 por población): diagnóstico del VCF, filtrado, diversidad genética y estructura poblacional (F<sub>ST</sub>, PCA y ADMIXTURE).

> **Uso de los datos.** Los datos de *Orestias* de este taller **no están publicados** y forman parte de una investigación en curso. Se entregan **solo para el trabajo de este curso**: por favor, no los compartas, no los subas a repositorios públicos y no los uses en otros trabajos, tesis o publicaciones. Si te interesan para otro fin, conversa con Pamela Morales. Al terminar el curso puedes borrar los archivos que descargaste a tu computador.

La lógica del día es: **mirar los datos → decidir filtros → calcular → interpretar**. En cada etapa hay preguntas marcadas como **Para pensar**: respóndelas antes de abrir las respuestas plegables.

---

## Orden de los archivos

| # | Archivo | Dónde se corre | Qué hace |
|---|---------|----------------|----------|
| 00 | `00_configuracion_cluster.md` | Clúster | Nodo de cómputo, ambiente conda, carpeta de trabajo y datos |
| 01 | `01a_diagnostico_VCF.md` | Clúster | Estadísticos del VCF crudo con VCFtools |
| 01 | `01b_diagnostico_vcf.R` | RStudio | Gráficos de diagnóstico y elección de umbrales |
| 02 | `02a_filtrado_VCF.md` | Clúster | Filtrado secuencial y LD pruning |
| 03 | `03a_Diversidad_genetica.md` | Clúster | Ho, He, F<sub>IS</sub> y π por población (π por sitio con pixy) |
| 03 | `03b_Diversidad_Genetica_Orestias.R` | RStudio | Gráficos y tablas de diversidad |
| 04 | `04a_Estructura_genetica.md` | Clúster | F<sub>ST</sub>, d<sub>XY</sub> (pixy), PCA y ADMIXTURE |
| 04 | `04_estructura.sbatch` | Clúster (`sbatch`) | Corre toda la guía 04 en un solo trabajo: F<sub>ST</sub>, PCA, ADMIXTURE y los gráficos de 04b, 04c y 04d |
| 04 | `04b_FST_Orestias.R` | RStudio | F<sub>ST</sub> y d<sub>XY</sub> entre pares de especies (divergencia antigua vs. reciente) |
| 04 | `04c_PCA_Orestias.R` | RStudio | PCA |
| 04 | `04d_Admixture_Orestias.R` | RStudio | CV error y barplots de ancestría |
| 05 | `05_ejercicio_sensibilidad.md` | Solo lectura | Demostración (resultados preparados por el equipo docente y mostrados en clase): ¿cuánto cambian los resultados según `--minDP` y `--maf`? |
| — | `00_config_local.R` | RStudio | Rutas, paleta y funciones comunes (lo usan todos los scripts R) |

---

## Estructura de carpetas

### En el clúster

```
~/Day03/
└── Resultados_Estudiante/      ← aquí se corre TODO
    ├── Orestias_15ind_variants.vcf.gz          ← 60 peces, 15 por población
    ├── Orestias_allsites_filtered.vcf.gz(.tbi) ← sitios variables e invariantes, para π
    ├── Ascotan.txt  Carcote.txt  Chungara.txt  Lauca.txt
    ├── metadatos_orestias.csv
    └── stats_full/             ← se crea en la guía 01a
```

### En tu computador

Crea una carpeta `Day03_local/` y pon **todos los scripts `.R` en su raíz**. Los resultados que descargues del clúster van en `datos/`, separados por etapa:

```
Day03_local/
├── 00_config_local.R
├── 01b_diagnostico_vcf.R
├── 03b_Diversidad_Genetica_Orestias.R
├── 04b_FST_Orestias.R
├── 04c_PCA_Orestias.R
├── 04d_Admixture_Orestias.R
├── datos/
│   ├── metadatos_orestias.csv
│   ├── 01_diagnostico/        ← archivos de stats_full/
│   ├── 03_diversidad/         ← het_*.het y orestias_pi.txt (pixy)
│   └── 04_estructura/         ← FST, orestias_dxy.txt (pixy), PCA y carpetas admix_seed*/
└── figuras/                   ← se crea sola
```

Antes de correr cualquier script en RStudio: **Session → Set Working Directory → To Source File Location**. No hay que editar ninguna ruta dentro de los scripts.

---

## Requisitos en R

- R ≥ 4.1 y el paquete `tidyverse` (incluye ggplot2 ≥ 3.4).
- Si no lo tienes: `install.packages("tidyverse")`.

## Metadatos

`metadatos_orestias.csv` tiene una fila por pez y al menos dos columnas:

| INDV | Poblacion |
|------|-----------|
| ASC01 | Ascotan |
| CHUN03 | Chungara |

Los nombres de población se escriben **sin tilde** en los archivos (`Ascotan`, `Carcote`, `Chungara`, `Lauca`); los gráficos los muestran con tilde.
