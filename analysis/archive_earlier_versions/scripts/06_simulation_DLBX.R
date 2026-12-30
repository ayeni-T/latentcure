#!/usr/bin/env Rscript
# Second simulation study (revision), run entirely with latentcure >= 0.3.0.
#   D: two-arm design validation of cure_n (size and power of the Wald test of a cure-fraction difference)
#   L: local alternatives rho_n = h / sqrt(n) for the law test
#   B: parametric-bootstrap law test (B = 499) against the asymptotic chi-square(1)
#   X: breadth (log-logistic latency, high cure fractions, random censoring, binomial count, gen. gamma fit)
# Usage:
#   Rscript scripts/06_simulation_DLBX.R setup                 -> tasks_D.csv, tasks_L.csv, tasks_B.csv, tasks_X.csv (prints array sizes)
#   Rscript scripts/06_simulation_DLBX.R run <STUDY> <TASK>    -> results2/<STUDY>_<TASK>.csv (one row per replicate)
#   Rscript scripts/06_simulation_DLBX.R test                  -> a few replicates of every study, with timings
suppressPackageStartupMessages(library(latentcure))
args <- commandArgs(trailingOnly = TRUE)
SIGMA <- 1 / 1.5; Bboot <- 499

## ---------------- designs ----------------
design <- function() {
  D <- expand.grid(p00 = c(0.2, 0.4), delta = c(0.10, 0.15), power = c(0.8, 0.9), u_tau = c(0.8, 0.9, 1),
                   law = c("poisson", "nb"), stringsAsFactors = FALSE)
  D0 <- expand.grid(p00 = c(0.2, 0.4), delta = 0, power = 0.8, u_tau = c(0.8, 0.9, 1), law = c("poisson", "nb"),
                    stringsAsFactors = FALSE)                                     # size: n planned for delta = 0.10
  D <- rbind(D, D0)
  D$n <- mapply(function(a, d, pw, u, l) cure_n(c(a, a + ifelse(d == 0, 0.10, d)), u_tau = u, power = pw, law = l)$n,
                D$p00, D$delta, D$power, D$u_tau, D$law)
  D$reps <- 2000; D$chunk <- 500
  L <- expand.grid(n = c(500, 1000, 2000, 5000), p0 = c(0.2, 0.5), target = c(0.5, 0.8), u_tau = 1)
  L$rho <- mapply(function(n, p0, pw) (qnorm(0.975) + qnorm(pw)) / sqrt(n * law_test_power(1, 1, p0, 1)$I_eff),
                  L$n, L$p0, L$target)
  L$reps <- 2000; L$chunk <- 500
  B <- expand.grid(n = c(50, 100, 200), p0 = c(0.2, 0.5), rho = c(0, 2), u_tau = 1)
  B$reps <- 2000; B$chunk <- 100
  mk <- function(sc, true_lat, fit_lat, law, cens, p0) expand.grid(scenario = sc, n = c(50, 200, 1000), p0 = p0,
    u_tau = c(0.9, 1), true_lat = true_lat, fit_lat = fit_lat, law = law, cens = cens, stringsAsFactors = FALSE)
  X <- rbind(mk("loglogistic", "loglogistic", "loglogistic", "working", "admin", c(0.2, 0.5)),
             mk("high_cure", "weibull", "weibull", "working", "admin", c(0.7, 0.9)),
             mk("random_cens", "weibull", "weibull", "working", "uniform", c(0.2, 0.5)),
             mk("binomial_count", "weibull", "weibull", "binomial", "admin", c(0.2, 0.5)),
             mk("gengamma_fit", "lognormal", "gengamma", "working", "admin", c(0.2, 0.5)))
  X$reps <- 5000; X$chunk <- 1250
  lst <- list(D = D, L = L, B = B, X = X)
  lapply(lst, function(d) { d$cell <- seq_len(nrow(d)); d })
}
tasks <- function(d) do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
  k <- ceiling(d$reps[i] / d$chunk[i])
  data.frame(cell = d$cell[i], chunk = seq_len(k), from = (seq_len(k) - 1) * d$chunk[i] + 1,
             to = pmin(seq_len(k) * d$chunk[i], d$reps[i]))
}))

## ---------------- one replicate per study ----------------
S <- function(d) survival::Surv(d$time, d$status)
fit2 <- function(d, dist, starts = 3) {
  f0 <- try(fit_cure(survival::Surv(time, status) ~ 1, data = d, dist = dist, law = "poisson", starts = starts), silent = TRUE)
  f1 <- if (inherits(f0, "try-error")) f0 else
    try(fit_cure(survival::Surv(time, status) ~ 1, data = d, dist = dist, law = "nb", starts = starts,
                 init = c(0.01, f0$par)), silent = TRUE)
  list(f0 = f0, f1 = f1)
}
single_out <- function(ff, d) {
  out <- c(events = sum(d$status), p0_pois = NA, se_pois = NA, lo_pois = NA, hi_pois = NA, p0_work = NA, se_work = NA,
           lo_work = NA, hi_work = NA, rho_hat = NA, LRT = NA, conv0 = NA, conv1 = NA)
  if (!inherits(ff$f0, "try-error")) { a <- cure_fraction(ff$f0)
    out[c("p0_pois", "se_pois", "lo_pois", "hi_pois", "conv0")] <- c(a$p0, a$se, a$lower, a$upper, ff$f0$convergence) }
  if (!inherits(ff$f1, "try-error")) { b <- cure_fraction(ff$f1)
    out[c("p0_work", "se_work", "lo_work", "hi_work", "conv1", "rho_hat")] <- c(b$p0, b$se, b$lower, b$upper, ff$f1$convergence, ff$f1$rho) }
  if (!inherits(ff$f0, "try-error") && !inherits(ff$f1, "try-error")) out["LRT"] <- max(2 * (ff$f1$loglik - ff$f0$loglik), 0)
  out
}
rep_D <- function(k) {
  n1 <- ceiling(k$n / 2); n0 <- k$n - n1; p01 <- k$p00 + k$delta
  est <- function(nn, p0) { d <- rcure(nn, p0, 0, "weibull", 0, SIGMA, k$u_tau)
    f <- try(fit_cure(survival::Surv(time, status) ~ 1, data = d, law = k$law, starts = 2), silent = TRUE)
    if (inherits(f, "try-error")) c(NA, NA, 1) else { a <- cure_fraction(f); c(a$p0, a$se, f$convergence) } }
  a0 <- est(n0, k$p00); a1 <- est(n1, p01); dif <- a1[1] - a0[1]; se <- sqrt(a0[2]^2 + a1[2]^2)
  c(p0_ctrl = a0[1], p0_trt = a1[1], diff = dif, se = se, reject = as.numeric(abs(dif / se) > qnorm(0.975)),
    cover = as.numeric(abs(dif - k$delta) <= qnorm(0.975) * se), conv = max(a0[3], a1[3]))
}
rep_L <- function(k) { d <- rcure(k$n, k$p0, k$rho, "weibull", 0, SIGMA, k$u_tau); single_out(fit2(d, "weibull", 2), d) }
rep_B <- function(k) {
  d <- rcure(k$n, k$p0, k$rho, "weibull", 0, SIGMA, k$u_tau)
  b <- try(law_test_bootstrap(survival::Surv(time, status) ~ 1, data = d, dist = "weibull", B = Bboot, cens = "fixed",
                              tau = attr(d, "tau"), starts = 1, quiet = TRUE), silent = TRUE)
  if (inherits(b, "try-error")) c(events = sum(d$status), LRT = NA, p_asym = NA, p_boot = NA, B_used = 0) else
    c(events = sum(d$status), LRT = b$LRT, p_asym = b$p.asymptotic, p_boot = b$p.bootstrap, B_used = b$B)
}
rep_X <- function(k) {
  d <- rcure(k$n, k$p0, 0, k$true_lat, 0, SIGMA, k$u_tau, law = k$law, m = 5, cens = k$cens)
  single_out(fit2(d, k$fit_lat, if (k$fit_lat == "gengamma") 4 else 3), d)
}
REP <- list(D = rep_D, L = rep_L, B = rep_B, X = rep_X)

run_task <- function(study, task, reps_override = NULL) {
  des <- design()[[study]]; tk <- tasks(des)[task, ]; k <- des[des$cell == tk$cell, ]
  idx <- if (is.null(reps_override)) tk$from:tk$to else tk$from + seq_len(reps_override) - 1
  res <- do.call(rbind, lapply(idx, function(r) { set.seed(20261222 + 100000 * match(study, names(REP)) + 10000 * k$cell + r)
    REP[[study]](k) }))
  data.frame(study = study, k[rep(1, length(idx)), ], rep = idx, res, row.names = NULL)
}

if (length(args) == 0 || args[1] == "setup") {
  des <- design()
  for (s in names(des)) { write.csv(des[[s]], sprintf("design_%s.csv", s), row.names = FALSE)
    tk <- tasks(des[[s]]); write.csv(tk, sprintf("tasks_%s.csv", s), row.names = FALSE)
    cat(sprintf("study %s: %d cells, %d array tasks  ->  sbatch --array=1-%d scripts/run_sim_DLBX.slurm %s\n",
                s, nrow(des[[s]]), nrow(tk), nrow(tk), s)) }
} else if (args[1] == "test") {
  cat("latentcure", as.character(packageVersion("latentcure")), "\n")
  des <- design()
  for (s in names(des)) { tk <- tasks(des[[s]])
    for (i in unique(c(1, nrow(tk)))) { tt <- system.time(o <- run_task(s, i, reps_override = if (s == "B") 1 else 3))
      cat(sprintf("study %s task %d (cell %d): %.1f s for %d reps\n", s, i, tk$cell[i], tt[3], nrow(o))) } }
} else if (args[1] == "run") {
  study <- args[2]; task <- as.integer(args[3]); dir.create("results2", showWarnings = FALSE)
  o <- run_task(study, task)
  write.csv(o, sprintf("results2/%s_%04d.csv", study, task), row.names = FALSE)
  cat("done", study, task, nrow(o), "reps\n")
}
