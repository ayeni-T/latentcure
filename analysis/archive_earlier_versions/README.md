# Earlier versions (not used by the paper)

These scripts and outputs come from the analysis rounds run with `latentcure` 0.3.0 to 0.4.1, before the
generalized-gamma correction of version 0.4.2. They are kept for provenance only: no current script reads them,
and none of the paper's tables or figures is built from them.

Every study was re-run with 0.4.2 using the original seeds (`scripts/sim6.R`, `scripts/real6.R`, `scripts/boot6.R`,
`scripts/sim7.R`, `scripts/local7.R`–`local9.R`). The paired comparison of the 0.4.2 results with the earlier runs
is `output/compare6_summary.csv` (Supplementary Table S38).

- `scripts/`: the numbered scripts `01_`–`19_` and their SLURM files (rounds 1–5, versions 0.3.0–0.4.1).
- `output/`: their summaries (`summary_*.csv`, `summary3_*.csv`, `sim_summary.csv`, `compare_041_*.csv`) and the
  folders `tables2/`, `tables3/`, `tables4/` and `validation_041/`.
