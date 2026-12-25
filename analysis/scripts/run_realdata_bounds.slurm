#!/bin/bash
#SBATCH --job-name=cure_real3
#SBATCH --account=math161r53
#SBATCH --partition=qCPU120
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=logs/real3_%j.out
#SBATCH --error=logs/real3_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tayeni2@gsu.edu

module load miniconda3/25.5.1
source activate ~/a2_env
cd "${SLURM_SUBMIT_DIR:-.}"
mkdir -p logs tables3
Rscript -e 'stopifnot(packageVersion("latentcure") >= "0.4.0")' || exit 1
Rscript scripts/11_real_data_bounds.R
