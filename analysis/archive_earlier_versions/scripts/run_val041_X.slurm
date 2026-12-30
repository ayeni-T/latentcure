#!/bin/bash
#SBATCH --job-name=valX041
#SBATCH --account=math161r53
#SBATCH --partition=qCPU120
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=12:00:00
#SBATCH --output=logs/valX_%A_%a.out
#SBATCH --error=logs/valX_%A_%a.err
#SBATCH --exclude=acidscn012,acidscn020
# Usage (from analysis/): sbatch --array=1-<N> scripts/run_val041_X.slurm   (N from "Rscript scripts/18_val041_X.R setup")
module load miniconda3/25.5.1
source activate ~/a2_env
cd "${SLURM_SUBMIT_DIR:-.}"
R_LIBS=~/R/lib041 Rscript scripts/18_val041_X.R run ${SLURM_ARRAY_TASK_ID}
