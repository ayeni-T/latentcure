# Analysis scripts (latentcure 0.4.2)

Every table and figure of the paper and its Supplementary Material is produced from these scripts with
latentcure 0.4.2, in two rounds of cluster runs. Round 6 re-ran the ten earlier simulation studies with the seeds of
the earlier rounds, so each replicate uses the same simulated data set as before, and `compare6.R` compares the
0.4.2 results with the earlier ones pair by pair. Round 7 added nine simulation studies, an E1684 bootstrap and the
analyses requested in the co-author reviews. The scripts of the earlier rounds (versions 0.3.0 to 0.4.1) are in the
history of this repository at tag `v0.4.1`.

Packages: R with `survival` and `latentcure` 0.4.2; `KMsurv` (BMT data) and `rstpm2` (spline cure model, `local8.R`);
Python 3 with `numpy`, `pandas` and `scipy`.

## 1. Results on a SLURM cluster

Run from a folder that holds the scripts, `data/e1684.csv` copied as `e1684.csv`, and the package installed in
its own library (`R CMD INSTALL -l ~/R/lib6 ..` from this folder, or from the package tarball).

### Round 6 (about 500 core-hours)

| Script | Output | Paper |
| --- | --- | --- |
| `scripts/sim6.R` (`run_sim6.slurm`) | the ten studies S1, S2, S3, D, L, B, X, N, T, Z, one task per call: `results6/<study>_<task>.csv`; `sim6.R setup` writes the task lists `tasks6_*.csv` and the designs `design6_*.csv` | Tables 3–4, S5–S15, Figure 2 |
| `scripts/real6.R` (`run_real6.slurm`) | theory tables, clinical fits for Wilms, BMT and E1684 under four latencies and two laws, multistart and bounds checks, profile intervals, finite-time contrasts, truncation study, curves: `tables6/`, `figdata6/` | Tables 1, 6, 7, S26–S29, Figures 1, 3, 4 |
| `scripts/boot6.R` (`run_boot6.slurm`) | parametric-bootstrap tests for eight clinical fits (B = 1999): `tables6/boot/` | Tables 6, S26 |
| `scripts/compare6.R` | paired comparison with the stored results of the earlier rounds: `compare6_summary.csv` | Table S38 |

### Round 7 (about 200 core-hours)

| Script | Output | Paper |
| --- | --- | --- |
| `scripts/sim7.R` (`run_sim7.slurm`; steps in `README_round7_cluster.md`) | studies M, L2, A, P, C, Q, I, R, W and the E1684 bootstrap E (1000 resamples, all eight models refitted): `results7/<study>_<task>.csv`; `sim7.R setup` writes `tasks7_*.csv`, `design7_*.csv`; `sim7.R test` runs one replicate per study | Tables 5, S17–S21, S23–S25, S34–S36 |

The per-replicate files `results6/` (about 440 MB) and `results7/` (about 130 MB) are not stored here.

## 2. Analyses that need no cluster (minutes)

```
Rscript scripts/local7.R data/e1684.csv output/local7     # latency-family and calendar design, mixture KL, rho profile,
                                                            # expected information, accrual, dropout and endpoints
Rscript scripts/local8.R data/e1684.csv output/local7     # sufficient-follow-up tests, u_tau of the eight models,
                                                            # spline cure model, E1684 AIC weights and model average
Rscript scripts/local9.R <round6 results6 folder> output/local7   # cutoff analysis (needs the study-T replicates),
                                                                    # R_K of the compounded model under censoring
```

| Output in `output/local7/` | Paper |
| --- | --- |
| `design_latency_family.csv`, `design_calendar.csv` | Table 2, Figure 5, Table S37 |
| `mixture_kl.csv` | Tables 5, S16 |
| `e1684_rho_profile.csv` | Table S33 |
| `expected_vs_observed_info.csv` | Table S3 |
| `design_accrual_dropout.csv`, `e1684_endpoints.csv` | Section 4.3, Table S22 |
| `followup_tests_np.csv`, `u_tau_eight_models.csv` | Section 6.5, Table S30 |
| `spline_cure.csv`, `spline_contrast_e1684.csv` | Section 6.3, Tables S31–S32 |
| `e1684_model_weights.csv`, `e1684_model_average.csv` | Section 6.3, Tables S34–S35 |
| `cutoff_T.csv` | Table S2 |
| `RK_compounded.csv` | Table S4 |

## 3. Summaries, tables, figures and checks (minutes on a laptop)

```
python3 scripts/summarise6.py <round6 folder> output/sum6      # one summary per round-6 study
cd output && Rscript ../scripts/theory6_extra.R && cd ..        # adds asymptotic columns to output/sum6
Rscript scripts/truth_I.R output/sum7/truth_I.csv              # true cure fractions of study I
python3 scripts/summarise7.py <round7 folder> output/sum7/truth_I.csv output/local7/mixture_kl.csv output/sum7
python3 scripts/make_tables6.py output/sum6 output/tables6 output <manuscript folder>
python3 scripts/make_tables7.py output/sum7 output/local7 <manuscript folder>
Rscript scripts/make_figures6.R output/sum6 output figures
Rscript scripts/make_figures7.R output/local7 figures
python3 scripts/check_numbers6.py <manuscript folder> figures
```

`make_tables6.py` and `make_tables7.py` write every LaTeX table of the main text and the Supplement into
`<manuscript folder>/tables/` and the numbers quoted in the text into `numbers.json` and `numbers7.json`, all from the
same unrounded results, to ensure consistency between main-text and supplement values. `check_numbers6.py` lists any number in
the text that is not in the results.

## Contents of `output/`

- `sum6/`, `sum7/`: summaries of every simulation study and of the E1684 bootstrap.
- `tables6/`, `figdata6/`: clinical and theory results of round 6; `tables6/boot/` the bootstrap tests.
- `local7/`: the analyses of section 2, with session information.
- `compare6_summary.csv`: paired comparison with the earlier versions (Table S38).
- `design6_*.csv`, `tasks6_*.csv`, `design7_*.csv`, `tasks7_*.csv`: simulation designs and task lists.

`archive_earlier_versions/` keeps the scripts and outputs of the rounds run with versions 0.3.0–0.4.1, for provenance only; nothing in the paper is built from them.

`figures/` holds Figures 1–5 and the values behind Figure 1; `sessionInfo.txt` the R session of the round-6 cluster
runs.
