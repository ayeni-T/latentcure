#!/bin/bash
#SBATCH --job-name=cure_r4
#SBATCH --account=math161r53
#SBATCH --partition=qCPU120
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=10:00:00
#SBATCH --output=logs/r4_%j.out
#SBATCH --error=logs/r4_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tayeni2@gsu.edu

module load miniconda3/25.5.1
source activate ~/a2_env
cd "${SLURM_SUBMIT_DIR:-.}"
mkdir -p logs tables4
L0=$(Rscript -e 'cat(dirname(system.file(package = "latentcure")))')
L1=${LIB041:-~/R/lib041}
echo "0.4.0 library: $L0"; echo "0.4.1 library: $L1"
# 1. distributional summaries of study N (reads the existing replicate files)
Rscript scripts/10_summarise_N_dist.R
# 2. 0.4.0 versus 0.4.1 on all real-data fits and on simulated small-sample data
Rscript scripts/12_compare_041.R "$L0" "$L1" 200
# 3. profile-likelihood intervals under 0.4.1
R_LIBS=$L1 Rscript scripts/13_profiles_041.R
echo "0.4.1 check done"
