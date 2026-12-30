#!/bin/bash
#SBATCH --job-name=val041gg
#SBATCH --account=math161r53
#SBATCH --partition=qCPU120
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=12:00:00
#SBATCH --array=1-6
#SBATCH --output=logs/valgg_%A_%a.out
#SBATCH --error=logs/valgg_%A_%a.err
#SBATCH --exclude=acidscn012,acidscn020
module load miniconda3/25.5.1
source activate ~/a2_env
cd "${SLURM_SUBMIT_DIR:-.}"
Rscript scripts/16_val041_gengamma.R ~/R/x86_64-pc-linux-gnu-library/4.4 ~/R/lib041 ${SLURM_ARRAY_TASK_ID} 200
