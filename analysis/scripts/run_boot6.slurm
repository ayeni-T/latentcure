#!/bin/bash
#SBATCH --job-name=cure_boot6
#SBATCH --account=math161r53
#SBATCH --partition=qCPU120
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=36:00:00
#SBATCH --array=1-8
#SBATCH --exclude=acidscn012,acidscn020
#SBATCH --output=logs/boot6_%A_%a.out
#SBATCH --error=logs/boot6_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tayeni2@gsu.edu
module load miniconda3/25.5.1
source activate ~/a2_env
export R_LIBS=~/R/lib6
cd ~/CURE_project/round6
Rscript boot6.R ${SLURM_ARRAY_TASK_ID} 1999
