#!/bin/bash
#SBATCH --job-name=cure_sim2
#SBATCH --account=math161r53
#SBATCH --partition=qCPU120
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --exclude=acidscn012,acidscn020
#SBATCH --output=logs/sim2_%x_%A_%a.out
#SBATCH --error=logs/sim2_%x_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tayeni2@gsu.edu

# Usage: sbatch --array=1-<N> scripts/run_sim_DLBX.slurm <STUDY>      (STUDY = D, L, B or X; N from "Rscript scripts/06_simulation_DLBX.R setup")
STUDY=$1
module load miniconda3/25.5.1
source activate ~/a2_env
cd "${SLURM_SUBMIT_DIR:-.}"
mkdir -p results2 logs
Rscript -e 'stopifnot(packageVersion("latentcure") >= "0.3.0")' || exit 1
Rscript scripts/06_simulation_DLBX.R run ${STUDY} ${SLURM_ARRAY_TASK_ID}
