#!/bin/bash
#SBATCH --job-name=cure_sim
#SBATCH --account=math161r53
#SBATCH --partition=qCPU120
#SBATCH --array=1-160
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:30:00
#SBATCH --exclude=acidscn012,acidscn020
#SBATCH --output=logs/cure_%A_%a.out
#SBATCH --error=logs/cure_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tayeni2@gsu.edu

# One array task = one design cell (160 cells x 5000 replicates), using the latentcure package.
module load miniconda3/25.5.1
source activate ~/a2_env
cd "${SLURM_SUBMIT_DIR:-.}"
mkdir -p results logs
Rscript -e 'library(latentcure); cat("latentcure", as.character(packageVersion("latentcure")), "\n")' || exit 1
Rscript scripts/01_simulation_S.R ${SLURM_ARRAY_TASK_ID} 5000
