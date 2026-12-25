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
| `scripts/*.slurm` | SLURM batch files used on the Georgia State ARCTIC cluster | |

`output/` holds the summaries reported in the paper (the copies returned from the cluster) and `figures/` the four figures. The per-replicate result folders (`results/`, `results2/`, `results3/`) are not stored in the repository.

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

## Software versions

The results in the paper were produced with R 4.4.3 on the Georgia State ARCTIC cluster, `survival` 3.8-12, `KMsurv` 0.1-6 and latentcure 0.3.0 (scripts 01–07), 0.4.0 (scripts 08–11) and 0.4.1 (scripts 12–13). Version 0.4.1 forms theta0 * G on the log scale; in 0.4.0 the latency distribution function G could underflow to zero at extreme parameter values. Script 12 shows that 0.4.1 reproduces all 24 real-data fits to within 1e-9 in log-likelihood, apart from one dispersed fit that changed by 0.003, and changes no test decision in 1600 simulated data sets (largest change in the likelihood-ratio statistic 0.009), so installing from this repository reproduces every reported result.

The full session under latentcure 0.4.1 is in `sessionInfo.txt`.
