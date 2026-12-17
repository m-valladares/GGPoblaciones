#!/usr/bin/env bash
#SBATCH -J estructura
#SBATCH -p mi100
#SBATCH --reservation=mi100_genom
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH -t 01:00:00
#SBATCH -o /home/courses/%u/Day03/Resultados_Estudiante/estructura_%j.out
# ==============================================================================
# Guía 04: todo el análisis de estructura genética en un solo trabajo.
#   1. FST entre los dos pares de especies (VCFtools)
#   2. PCA (PLINK 2)
#   3. ADMIXTURE, K = 2 a 5, con 3 semillas
#   4. Gráficos con los scripts de R 04b, 04c y 04d
#   5. Carpeta descarga_04/, ordenada igual que Day03_local, lista para descargar
#
# Uso (desde el nodo de acceso; no hace falta srun):
#   cd ~/Day03/Resultados_Estudiante
#   cp /home/courses/student29/Day03/scripts_R/04_estructura.sbatch .
#   sbatch 04_estructura.sbatch
#
# Avance y resultados: estructura_<número del trabajo>.out, en esta misma carpeta.
# ==============================================================================
set -euo pipefail

TRABAJO=/home/courses/${USER}/Day03/Resultados_Estudiante
DOCENTE=/home/courses/student29/Day03
DATOS=${DOCENTE}/Data_15ind
SCRIPTS_R=${DOCENTE}/scripts_R
ENV_VCF_DOCENTE=/home/courses/student29/.conda/envs/filt_vcf
ENV_R=/home/courses/student29/.conda/envs/r_taller   # ambiente conda con R + tidyverse (preparación docente)
HILOS=${SLURM_CPUS_PER_TASK:-2}

cd "${TRABAJO}"
echo "=== Inicio: $(date) | usuario: ${USER} | nodo: $(hostname)"

# ------------------------------------------------------------------------------
# 0. Revisar las entradas. Si falta alguna (por ejemplo, no alcanzaste a terminar
#    la guía 02), se copia la del equipo docente y se avisa en el .out.
# ------------------------------------------------------------------------------
for f in Orestias_maf.recode.vcf Orestias_FINAL_PCA.vcf; do
  if [[ ! -s "${f}" ]]; then
    if [[ -s "${DOCENTE}/Results/${f}" ]]; then
      cp "${DOCENTE}/Results/${f}" .
      echo "[AVISO] No encontré ${f}: usé la copia del equipo docente."
    else
      echo "[ERROR] No encontré ${f} ni su copia en ${DOCENTE}/Results/. Avisa al equipo docente."
      exit 1
    fi
  fi
done
for f in Ascotan.txt Carcote.txt Chungara.txt Lauca.txt metadatos_orestias.csv; do
  [[ -s "${f}" ]] || cp "${DATOS}/${f}" .
done
mkdir -p pixy_resultados
[[ -s pixy_resultados/orestias_dxy.txt ]] || cp "${DATOS}/pixy_resultados/orestias_dxy.txt" pixy_resultados/

# Programas: VCFtools está en el ambiente filt_vcf (guía 00); PLINK 2 y ADMIXTURE, como módulos.
# R (con tidyverse) está en el ambiente r_taller y se activa en la parte 4.
module purge
module load miniconda3/24.7.1-zen4-5
source "$(conda info --base)/etc/profile.d/conda.sh"
set +u   # los scripts internos de conda usan variables no definidas
conda activate filt_vcf 2>/dev/null || conda activate "${ENV_VCF_DOCENTE}"
module load intel/2022.00 PLINK/2.00-linux-avx2 ADMIXTURE/1.3.0-x86_64
set -u
for prog in vcftools plink2 admixture; do
  command -v "${prog}" > /dev/null || { echo "[ERROR] No encuentro ${prog}. Avisa al equipo docente."; exit 1; }
done

# ------------------------------------------------------------------------------
# 1. FST (Weir y Cockerham): divergencia antigua y reciente
# ------------------------------------------------------------------------------
echo "=== 1. FST: $(date +%H:%M:%S)"
vcftools --vcf Orestias_maf.recode.vcf --weir-fst-pop Ascotan.txt --weir-fst-pop Carcote.txt \
  --out FST_Antigua_Ascotan_Carcote > FST_Antigua_Ascotan_Carcote.log 2>&1
vcftools --vcf Orestias_maf.recode.vcf --weir-fst-pop Lauca.txt --weir-fst-pop Chungara.txt \
  --out FST_Reciente_Lauca_Chungara > FST_Reciente_Lauca_Chungara.log 2>&1

# ------------------------------------------------------------------------------
# 2. PCA con todos los PCs posibles (60 peces -> 59)
# ------------------------------------------------------------------------------
echo "=== 2. PCA: $(date +%H:%M:%S)"
plink2 --vcf Orestias_FINAL_PCA.vcf --double-id --allow-extra-chr \
  --pca 59 --threads "${HILOS}" --out orestias_pca_results > /dev/null

# ------------------------------------------------------------------------------
# 3. ADMIXTURE: archivo binario de PLINK, scaffolds renombrados a 0, K = 2 a 5 x 3 semillas
# ------------------------------------------------------------------------------
echo "=== 3. ADMIXTURE: $(date +%H:%M:%S)"
plink2 --vcf Orestias_FINAL_PCA.vcf --double-id --allow-extra-chr --max-alleles 2 \
  --make-bed --threads "${HILOS}" --out orestias_admix > /dev/null
cp orestias_admix.bim orestias_admix.bim.bak
awk 'BEGIN{OFS="\t"} {$1=0; print}' orestias_admix.bim.bak > orestias_admix.bim

for SEED in 1 2 3; do
  mkdir -p admix_seed${SEED}
  cd admix_seed${SEED}
  for K in 2 3 4 5; do
    admixture -s ${SEED} --cv ../orestias_admix.bed ${K} -j${HILOS} > log_K${K}.out 2>&1
  done
  cd ..
  echo "    semilla ${SEED} lista: $(date +%H:%M:%S)"
done

# ------------------------------------------------------------------------------
# 4. Carpeta para descargar (igual que Day03_local) y gráficos con R
# ------------------------------------------------------------------------------
echo "=== 4. Gráficos en R: $(date +%H:%M:%S)"
DESC=${TRABAJO}/descarga_04
rm -rf "${DESC}"
mkdir -p "${DESC}/datos/04_estructura"
cp metadatos_orestias.csv "${DESC}/datos/"
cp FST_*.weir.fst FST_*.log pixy_resultados/orestias_dxy.txt \
   orestias_pca_results.eigen* orestias_admix.fam "${DESC}/datos/04_estructura/"
cp -r admix_seed1 admix_seed2 admix_seed3 "${DESC}/datos/04_estructura/"

if [[ -d "${ENV_R}" ]]; then set +u; conda activate "${ENV_R}"; set -u; fi
R_LISTO=no
if [[ -d "${SCRIPTS_R}" ]] && command -v Rscript > /dev/null; then
  if Rscript -e 'quit(status = !requireNamespace("tidyverse", quietly = TRUE))' > /dev/null 2>&1; then
    R_LISTO=si
  else
    echo "[AVISO] R está, pero sin el paquete tidyverse."
  fi
fi

if [[ "${R_LISTO}" == si ]]; then
  # Los scripts se leen desde la carpeta docente; solo la configuración se copia
  # (los scripts la cargan con source() desde el directorio de trabajo) y se borra al final.
  cp "${SCRIPTS_R}/00_config_local.R" "${DESC}/"
  cd "${DESC}"
  for s in 04b_FST_Orestias.R 04c_PCA_Orestias.R 04d_Admixture_Orestias.R; do
    echo "--- ${s}"
    Rscript "${SCRIPTS_R}/${s}" || echo "[ERROR] ${s} falló: revisa el mensaje de arriba. Puedes correrlo en RStudio, en tu computador."
  done
  rm -f 00_config_local.R Rplots.pdf
  cd "${TRABAJO}"
else
  echo "[AVISO] No pude usar R en el clúster: corre 04b, 04c y 04d en RStudio, en tu computador."
fi

# ------------------------------------------------------------------------------
# 5. Resumen para la discusión
# ------------------------------------------------------------------------------
echo
echo "==================== RESUMEN ===================="
grep -H "Fst estimate" FST_Antigua_Ascotan_Carcote.log FST_Reciente_Lauca_Chungara.log || true
echo
echo "% de la varianza (PC1 a PC5):"
awk '{v[NR]=$1; s+=$1} END {for (i=1; i<=5; i++) printf "  PC%d: %.1f%%\n", i, 100*v[i]/s}' orestias_pca_results.eigenval
echo
echo "CV error de ADMIXTURE:"
grep -H "CV error" admix_seed*/log_K*.out || true
echo
echo "Para descargar: la carpeta ${DESC}"
echo "  (adentro: datos/ y figuras/, igual que en tu Day03_local)"
echo "=== Fin: $(date)"
