#!/bin/bash
#SBATCH --job-name=cure_boot
#SBATCH --account=math161r53
#SBATCH --partition=qCPU120
#SBATCH --array=1-8
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --exclude=acidscn012,acidscn020
#SBATCH --output=logs/boot_%A_%a.out
#SBATCH --error=logs/boot_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tayeni2@gsu.edu
# Parametric-bootstrap law tests (B = 1999) for the clinical data; needs tables2/top2.rds from 04_real_data.R.
module load miniconda3/25.5.1
source activate ~/a2_env
cd "${SLURM_SUBMIT_DIR:-.}"
mkdir -p logs
Rscript scripts/05_boot_realdata.R ${SLURM_ARRAY_TASK_ID} 1999
