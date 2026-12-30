#!/bin/bash
#SBATCH --job-name=cure_real2
#SBATCH --account=math161r53
#SBATCH --partition=qCPU120
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --exclude=acidscn012,acidscn020
#SBATCH --output=logs/real2_%j.out
#SBATCH --error=logs/real2_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tayeni2@gsu.edu
# Theory tables and real-data analysis for the revision (latentcure >= 0.3.0).
module load miniconda3/25.5.1
source activate ~/a2_env
cd "${SLURM_SUBMIT_DIR:-.}"
mkdir -p logs
Rscript -e 'stopifnot(packageVersion("latentcure") >= "0.3.0"); for (p in c("survival","KMsurv")) stopifnot(requireNamespace(p, quietly = TRUE))' || exit 1
Rscript scripts/03_theory.R
Rscript scripts/04_real_data.R
