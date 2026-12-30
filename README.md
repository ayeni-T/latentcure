# latentcure

Cure-fraction inference, near-redundancy diagnostics and trial design for latent-cause survival models in R.

The promotion-time (latent-cause) cure model writes the population survival function as

```
S_pop(t) = phi{1 - G(t)},    p0 = phi(0) = exp(-theta0)
```

where `G` is the latency distribution, `phi` the probability generating function of the latent count and `p0` the cure fraction. The working model `S(t) = {1 + rho G(t)}^(-theta / rho)` contains the Poisson law (`rho = 0`) and dispersed (`rho > 0`) and binomial-type (`-1 < rho < 0`) laws.

The package provides:

- fitting of Poisson and dispersed latent-cause cure models with Weibull, lognormal, log-logistic or generalized-gamma latency and covariates in the cure and latency parts (`fit_cure()`, `cure_fraction()`, `pop_survival()`);
- the efficient information about the latent-count parameter and its efficient fraction, which diagnose near-redundancy (`efficient_fraction()`, `cure_information()`, `rho_info_bound()`);
- tests of the Poisson law: asymptotic likelihood ratio, efficient score and parametric bootstrap (`law_test()`, `score_test()`, `law_test_bootstrap()`), with boundary diagnostics (version 0.4.0);
- cure-fraction, survival and restricted-mean contrasts with bounded intervals (`cure_contrast()`, `survival_contrast()`) and profile-likelihood intervals for a difference in cure fractions (`profile_contrast()`, version 0.4.0);
- trial-planning tools: the follow-up inflation factor, the follow-up required for a target precision, a follow-up check for fitted models, a two-arm sample size for a difference in cure fractions and the power of the test of the Poisson law (`followup_inflation()`, `followup_required()`, `followup_check()`, `cure_n()`, `law_test_power()`);
- simulation from Poisson, dispersed and binomial latent-cause models (`rcure()`).

## Installation

```r
# install.packages("remotes")
remotes::install_github("ayeni-T/latentcure")
```

`survival` is required; `testthat` is needed only for the tests.

## Example

```r
library(latentcure)
library(survival)

e   <- read.csv("https://raw.githubusercontent.com/ayeni-T/latentcure/main/analysis/data/e1684.csv")
e   <- e[complete.cases(e[, c("FAILTIME", "FAILCENS", "TRT")]), ]
fit <- fit_cure(Surv(FAILTIME, FAILCENS) ~ TRT, latency = ~ TRT, data = e, dist = "lognormal")
fit
nd  <- data.frame(TRT = c(0, 1))                  # observation (reference), interferon
cure_contrast(fit, nd)                            # difference in cure fractions, Wald interval
profile_contrast(fit, nd)                         # profile-likelihood interval
survival_contrast(fit, nd, times = c(2, 5), tau = 9)   # finite-time contrasts
followup_check(fit)                               # is follow-up long enough for the cure fraction?
law_test(Surv(FAILTIME, FAILCENS) ~ TRT, latency = ~ TRT, data = e, dist = "lognormal")

followup_required(0.4, c = c(0.1, 0.25), mu = 0, sigma = 1 / 1.5)   # follow-up for a target precision
cure_n(p0 = c(0.30, 0.45), u_tau = 0.9)                              # two-arm sample size
```

## Reproducing the paper

The `analysis/` folder holds the scripts that reproduce every table and figure of

> Ayeni, T. M., Zhao, Y. and Nadarajah, S. How much follow-up does a cure fraction need? Near-redundancy and trial design in promotion-time cure models. (Manuscript in preparation.)

Every simulation study and clinical analysis was run with latentcure 0.4.2, with the same seeds as the earlier rounds, so all tables come from one package version. `sim6.R`, `real6.R` and `boot6.R` produce the results on a SLURM cluster; `summarise6.py` and `theory6_extra.R` summarise them; `make_tables6.py` and `make_figures6.R` build every table and figure of the paper and its supplement; `check_numbers6.py` checks the numbers in the text against the results; `compare6.R` compares the results with those of the earlier versions on identical data. The scripts of the earlier rounds (versions 0.3.0 to 0.4.1) remain in the history of this repository at tag `v0.4.1`.

See `analysis/README.md`.

## Interpretation

- The cure fraction describes time beyond the end of follow-up, so it depends on how the latency is extrapolated. Fit several latencies and report finite-time contrasts beside the cure fraction.
- The efficient information about the latent-count parameter is a small fraction of its known-latency value (about 3–5% for Weibull and lognormal latency with complete data, and below 1% when follow-up covers 80% of the latency distribution) and is zero to first order under log-logistic latency. A dispersion estimate that ends at its numerical range (`rho_at_bound`) should not be interpreted.
- An undefined efficient-score statistic (non-positive estimated efficient information) is an inconclusive result, not a non-rejection.

## Citation

If you use latentcure, please cite the accompanying paper (full citation on publication) and the package:

> Ayeni, T. M., Zhao, Y. and Nadarajah, S. (2026). latentcure: Identifiability Diagnostics and Design for Latent-Cause Cure Models (R package), version 0.4.2. https://github.com/ayeni-T/latentcure

## Data

The analyses use three public data sets: the National Wilms Tumor Study data (`nwtco`, R package `survival`), the bone marrow transplant data (`bmt`, R package `KMsurv`) and the ECOG E1684 melanoma trial data from the R package `smcure` (Cai et al., 2012), a copy of which is in `analysis/data/e1684.csv`. Columns: `TRT` (1 = interferon alfa-2b), `FAILTIME` (years), `FAILCENS` (1 = relapse or death), `AGE` (centred), `SEX`.

## License

GPL (>= 3).
