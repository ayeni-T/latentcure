#!/bin/bash
#SBATCH --job-name=cure_sim6
#SBATCH --account=math161r53
#SBATCH --partition=qCPU120
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=08:00:00
#SBATCH --exclude=acidscn012,acidscn020
#SBATCH --output=logs/sim6_%x_%A_%a.out
#SBATCH --error=logs/sim6_%x_%A_%a.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=tayeni2@gsu.edu
# Usage (from ~/CURE_project/round6): sbatch --array=1-<N>%150 --time=<HH:MM:SS> run_sim6.slurm <STUDY>
# The array sizes and time limits for every study are printed by "Rscript sim6.R setup".
STUDY=$1
module load miniconda3/25.5.1
source activate ~/a2_env
export R_LIBS=~/R/lib6
cd ~/CURE_project/round6
mkdir -p results6 logs
Rscript sim6.R run ${STUDY} ${SLURM_ARRAY_TASK_ID}
