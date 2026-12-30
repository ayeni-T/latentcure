#!/bin/bash
#SBATCH --job-name=cure_real6
#SBATCH --account=math161r53
#SBATCH --partition=qCPU120
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --exclude=acidscn012,acidscn020
#SBATCH --output=logs/real6_%j.out
#SBATCH --error=logs/real6_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tayeni2@gsu.edu
module load miniconda3/25.5.1
source activate ~/a2_env
export R_LIBS=~/R/lib6
cd ~/CURE_project/round6
mkdir -p logs
Rscript real6.R
