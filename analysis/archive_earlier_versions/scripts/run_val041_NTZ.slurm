#!/bin/bash
#SBATCH --job-name=val041
#SBATCH --account=math161r53
#SBATCH --partition=qCPU120
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=06:00:00
#SBATCH --output=logs/val041_%A_%a.out
#SBATCH --error=logs/val041_%A_%a.err
#SBATCH --exclude=acidscn012,acidscn020
# Usage (from analysis/): sbatch --array=1-<N> scripts/run_val041_NTZ.slurm     (N from "Rscript scripts/15_val041_NTZ.R setup")
module load miniconda3/25.5.1
source activate ~/a2_env
cd "${SLURM_SUBMIT_DIR:-.}"
R_LIBS=~/R/lib041 Rscript scripts/15_val041_NTZ.R run ${SLURM_ARRAY_TASK_ID}
