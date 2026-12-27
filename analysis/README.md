# Analysis scripts

Run from this folder (`analysis/`) after installing the package from the repository root (`R CMD INSTALL ..`). Every script reads and writes relative to this folder.

| Script | Output | Paper |
| --- | --- | --- |
| `scripts/01_simulation_S.R` | One design cell of studies S1–S3 (160 cells, 5000 replicates): `results/cell_*.csv` | Table 3, Figure 2 |
| `scripts/02_summarise_S.R` | `sim_summary.csv` | Table 3, Figure 2 |
| `scripts/03_theory.R` | Efficient fraction over a grid, cure-fraction variances, design table: `tables2/theory_*.csv` | Section 3, Table 1, Figure 1 |
| `scripts/04_real_data.R` | Wilms, BMT and E1684 fits, law tests, cure fractions and contrasts, finite-time contrasts, follow-up truncation: `tables2/`, `figdata2/` | Tables 6–8, B5, Figures 3–4 |
| `scripts/05_boot_realdata.R` | Parametric-bootstrap tests of the Poisson law for the clinical data (B = 1999): `tables2/boot/` | Table 6 |
| `scripts/06_simulation_DLBX.R` | One task of studies D (two-arm design), L (local alternatives), B (bootstrap test) and X (additional scenarios): `results2/` | Tables 5, B1–B3, B6 |
| `scripts/07_summarise_DLBX.R` | `summary_D.csv`, `summary_L.csv`, `summary_B.csv`, `summary_X.csv` | as above |
| `scripts/08_simulation_NTZ.R` | One task of studies N (numerical bounds), T (bootstrap diagnostics) and Z (efficient-score test): `results3/` | Tables 4, B7–B9 |
| `scripts/09_summarise_NTZ.R` | `summary3_N.csv`, `summary3_T.csv`, `summary3_Z.csv` | as above |
| `scripts/10_summarise_N_dist.R` | Distribution of the change in the dispersed-model cure fraction across numerical ranges, coverage by fit type: `summary3_N_dist.csv` | Table 4(b) |
| `scripts/11_real_data_bounds.R` | Law tests under four numerical ranges, efficient-score tests, profile likelihoods: `tables3/` | Section 6 |
| `scripts/12_compare_041.R` | latentcure 0.4.0 against 0.4.1 on all real-data fits and 1600 simulated data sets: `compare_041_real.csv`, `compare_041_sim.csv` | Section 5.1 |
| `scripts/13_profiles_041.R` | Profile-likelihood intervals under 0.4.1: `tables4/` | Section 6 |
| `scripts/14_figures.R` | Figures 1–4 in this folder (`fig1_theory.png` … `fig4_followup.png`) | Figures 1–4 |
| `scripts/15_val041_NTZ.R` | Paired re-run of studies N, T and Z under 0.4.1 with the same seeds: `results41/` | Table B9 |
| `scripts/16_val041_gengamma.R` | Generalized-gamma fits under 0.4.0 and 0.4.1 on the same data: `val_gg/` | Table B9 |
| `scripts/17_compare_val041.R` | Paired comparison with the stored 0.4.0 replicates: `val_N.csv`, `val_T.csv`, `val_Z.csv`, `val_GG.csv` | Table B9 |
| `scripts/18_val041_X.R` | Study X under 0.4.1: generalized-gamma cells in full, other cells first 1250 replicates: `results2_041/` | Tables 3(b), B3, B9 |
| `scripts/19_compare_val041_X.R` | Paired comparison with the 0.3.0 replicates; 0.4.1 summaries of the generalized-gamma cells: `valX_paired.csv`, `valX_summary_041.csv` | Tables 3(b), B3, B9 |
| `scripts/*.slurm` | SLURM batch files used on the Georgia State ARCTIC cluster | |

`output/` holds the summaries reported in the paper (in `summary_X.csv` the 12 generalized-gamma cells are from 0.4.1, marked in the `software` column; `output/validation_041/` holds the outputs of scripts 15–19) (the copies returned from the cluster) and `figures/` the four figures. The per-replicate result folders (`results/`, `results2/`, `results3/`) are not stored in the repository.

## Real data and theory (about 1–3 hours on one core)

```r
install.packages(c("survival", "KMsurv"))
source("scripts/03_theory.R")
source("scripts/04_real_data.R")
source("scripts/11_real_data_bounds.R")
```

The bootstrap tests (`05_boot_realdata.R`, eight tasks) are best run as a job array.

## Simulation (HPC)

On a SLURM cluster, set your account in the `#SBATCH --account=` line of each `.slurm` file (and the module, conda environment, partition and mail address to suit your system), then from this folder:

```bash
mkdir -p logs
# studies S1-S3 (latentcure >= 0.3.0)
sbatch --array=1-160 scripts/run_sim_S.slurm
Rscript scripts/02_summarise_S.R                       # after all 160 cells exist

# theory tables, real data and bootstrap tests
JID=$(sbatch --parsable scripts/run_realdata.slurm)
sbatch --array=1-8 --dependency=afterok:$JID scripts/run_boot.slurm

# studies D, L, B, X
Rscript scripts/06_simulation_DLBX.R setup             # writes the task lists and prints the array sizes
sbatch --array=1-240 scripts/run_sim_DLBX.slurm D
sbatch --array=1-64  scripts/run_sim_DLBX.slurm L
sbatch --array=1-240 scripts/run_sim_DLBX.slurm B
sbatch --array=1-240 scripts/run_sim_DLBX.slurm X
Rscript scripts/07_summarise_DLBX.R                    # after all 784 task files exist

# studies N, T, Z and real-data checks (latentcure >= 0.4.0)
Rscript scripts/08_simulation_NTZ.R setup
sbatch --array=1-128 scripts/run_sim_NTZ.slurm N
sbatch --array=1-320 scripts/run_sim_NTZ.slurm T
sbatch --array=1-112 scripts/run_sim_NTZ.slurm Z
sbatch scripts/run_realdata_bounds.slurm
Rscript scripts/09_summarise_NTZ.R                     # after all 560 task files exist

# 0.4.0 against 0.4.1, distributional summaries of study N, profiles under 0.4.1
# (0.4.0 in the default library, 0.4.1 in a second library given by LIB041)
R CMD INSTALL -l ~/R/lib041 ..
sbatch --export=ALL,LIB041=$HOME/R/lib041 scripts/run_check_041.slurm

Rscript scripts/14_figures.R
```

Approximate cost: studies N, T and Z about 50 CPU-hours in all, mostly study T.

## Validation of 0.4.1 (scripts 15–19)

After the software check, run from this folder with 0.4.0 in the default library and 0.4.1 in `~/R/lib041`
(the stored `results2/` and `results3/` replicates are needed for the paired comparisons):

```bash
R_LIBS=~/R/lib041 Rscript scripts/15_val041_NTZ.R setup        # 272 tasks
sbatch --array=1-272 scripts/run_val041_NTZ.slurm
sbatch scripts/run_val041_gengamma.slurm
R_LIBS=~/R/lib041 Rscript scripts/18_val041_X.R setup          # 96 tasks
sbatch --array=1-96 scripts/run_val041_X.slurm
# when all jobs have finished
Rscript scripts/17_compare_val041.R
R_LIBS=~/R/lib041 Rscript scripts/19_compare_val041_X.R
```

## Software versions

| Results | latentcure version |
| --- | --- |
| Studies S1–S3, D, L, B (scripts 01–07) | 0.3.0 |
| Study X, non-generalized-gamma scenarios | 0.3.0, with paired validation under 0.4.1 (1250 replicates per cell) |
| Study X, generalized-gamma scenarios | 0.4.1 (re-run in full, script 18) |
| Studies N, T and Z (scripts 08–11) | 0.4.0, with targeted validation under 0.4.1 (script 15) |
| Clinical fits | 0.3.0 and 0.4.0, reproduced with 0.4.1; profile intervals and multi-start checks with 0.4.1 (scripts 12–13) |

Version 0.4.1 evaluates theta0 * G on the logarithmic scale to mitigate numerical underflow at extreme parameter
values. The earlier versions (0.3.0 and 0.4.0 share the same likelihood code) could return spuriously large
log-likelihoods for generalized-gamma fits; in the paired re-runs no test decision changed in studies N and Z or in
the non-generalized-gamma cells of study X, and one of 4000 bootstrap decisions changed in study T (Table B9 of the
paper). R 4.4.3, `survival` 3.8-12 and `KMsurv` 0.1-6 were used on the Georgia State ARCTIC cluster; the full session
under 0.4.1 is in `sessionInfo.txt`.
