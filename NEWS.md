# latentcure 0.4.2

* Generalized-gamma latency with shape Q < 0: the latency distribution function is now computed on the log
  scale where k exp(Qz) underflows (log(k) + Qz < -700). Version 0.4.1 returned G = 1 exactly in that region,
  which inflated the dispersed log-likelihood at extreme parameter values (for example, a log-likelihood of +59
  against -37.5 under the Poisson model for 50 observations). On identical simulated data sets (lognormal
  latency, n = 50, generalized-gamma fit) the share of likelihood-ratio statistics above 20 fell from 4-13% to
  0%. The clinical fits of the accompanying paper are unchanged.
* `followup_inflation()`: the column `sd_per_patient` is renamed `sd_coef` (asymptotic standard-deviation
  coefficient of the cure-fraction estimator, so that SE is approximately sd_coef / sqrt(n)).
* Regression tests for the generalized-gamma upper tail.

# latentcure 0.4.1

* The term theta0 * G is formed on the log scale. In 0.4.0 the latency distribution function G could underflow to zero at extreme parameter values, which removed the survival term from the log-likelihood and could give spurious likelihood values far from the maximum.
* `profile_contrast()` warns when a constrained fit exceeds the unconstrained maximum.
* Checked against 0.4.0 on all 24 real-data fits of the paper (identical to within 1e-9 in log-likelihood, apart from one dispersed fit that changed by 0.003) and on 1600 simulated data sets (no test decision changed; largest change in the likelihood-ratio statistic 0.009).

# latentcure 0.4.0

* `fit_cure()`, `law_test()` and `law_test_bootstrap()` gain `bounds` (numerical range of log(1 + rho)) and report `rho_at_bound`.
* `law_test_bootstrap(diagnostics = TRUE)` returns per-replicate events, estimates, boundary indicators and score statistics.
* New `score_test()`: efficient-score test of the Poisson law; an undefined statistic (non-positive estimated efficient information) is reported as inconclusive.
* New `profile_contrast()`: profile-likelihood interval for a difference in cure fractions.

# latentcure 0.3.0

* Generalized-gamma latency.
* `cure_contrast()` and `survival_contrast()` for cure-fraction, survival and restricted-mean contrasts with bounded intervals.
* `law_test_bootstrap()`: parametric-bootstrap test of the Poisson law.
* `followup_required()`: follow-up needed for a target precision of the cure fraction.

# latentcure 0.2.0

* Version used for the first simulation study and real-data analyses.
