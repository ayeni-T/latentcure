#!/usr/bin/env Rscript
# Third-round simulation checks, run with latentcure >= 0.4.0.
#   N: sensitivity to the numerical bounds on log(1 + rho): settings A [-7, 8], B [-9, 10], C [-9, 12] (current),
#      D [-12, 15], fitted to the same data sets (small samples, weak information).
#   T: diagnostics of the parametric-bootstrap law test at n = 50 and 100 (B = 499), with fixed and
#      reverse-Kaplan-Meier censoring, and bootstrap calibration of the efficient-score statistic.
#   Z: size and power of the efficient-score test against the likelihood-ratio test.
# Usage:
#   Rscript scripts/08_simulation_NTZ.R setup                 -> design_*.csv, tasks_*.csv (prints the sbatch lines)
#   Rscript scripts/08_simulation_NTZ.R test                  -> a few replicates of every study, with timings
#   Rscript scripts/08_simulation_NTZ.R run <STUDY> <TASK>    -> results3/<STUDY>_<TASK>.csv (one row per replicate)
suppressPackageStartupMessages(library(latentcure))
stopifnot(packageVersion("latentcure") >= "0.4.0")
args <- commandArgs(trailingOnly = TRUE)
SIGMA <- 1 / 1.5; Bboot <- 499
BOUNDS <- list(A = c(-7, 8), B = c(-9, 10), C = c(-9, 12), D = c(-12, 15))

## ---------------- designs ----------------
design <- function() {
  N <- expand.grid(n = c(50, 100), p0 = c(0.2, 0.5), u_tau = c(0.8, 1), rho = c(0, 1))
  N$reps <- 2000; N$chunk <- 250
  T <- expand.grid(n = c(50, 100), p0 = c(0.2, 0.5), cens = c("fixed", "km"), u_tau = 1, rho = 0,
                   stringsAsFactors = FALSE)
  T$reps <- 2000; T$chunk <- 50
  Z <- expand.grid(n = c(50, 200, 1000), p0 = c(0.2, 0.5), u_tau = c(0.8, 1), rho = c(0, 2), dist = "weibull",
                   stringsAsFactors = FALSE)
  Z <- rbind(Z, expand.grid(n = c(200, 1000), p0 = c(0.2, 0.5), u_tau = 1, rho = 0, dist = "loglogistic",
                            stringsAsFactors = FALSE))
  Z$reps <- 2000; Z$chunk <- 500
  lapply(list(N = N, T = T, Z = Z), function(d) { d$cell <- seq_len(nrow(d)); d })
}
tasks <- function(d) do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
  k <- ceiling(d$reps[i] / d$chunk[i])
  data.frame(cell = d$cell[i], chunk = seq_len(k), from = (seq_len(k) - 1) * d$chunk[i] + 1,
             to = pmin(seq_len(k) * d$chunk[i], d$reps[i]))
}))

## ---------------- one replicate per study ----------------
F1 <- survival::Surv(time, status) ~ 1
rep_N <- function(k) {
  d <- rcure(k$n, k$p0, k$rho, "weibull", 0, SIGMA, k$u_tau)
  out <- c(events = sum(d$status))
  f0 <- try(fit_cure(F1, data = d, law = "poisson", starts = 3), silent = TRUE)
  if (inherits(f0, "try-error")) return(out)
  a <- cure_fraction(f0); out <- c(out, ll0 = f0$loglik, p0_pois = a$p0, lo_pois = a$lower, hi_pois = a$upper)
  for (b in names(BOUNDS)) {
    f1 <- try(fit_cure(F1, data = d, law = "nb", starts = 3, init = c(0.01, f0$par), bounds = BOUNDS[[b]]), silent = TRUE)
    v <- if (inherits(f1, "try-error")) rep(NA, 7) else { c1 <- cure_fraction(f1)
      c(f1$loglik, f1$rho, f1$rho_at_bound, max(2 * (f1$loglik - f0$loglik), 0), c1$p0, c1$lower, c1$upper) }
    out <- c(out, setNames(v, paste0(c("ll1", "rho", "atb", "LRT", "p0", "lo", "hi"), "_", b)))
  }
  out
}
rep_T <- function(k) {
  d <- rcure(k$n, k$p0, k$rho, "weibull", 0, SIGMA, k$u_tau)
  b <- try(law_test_bootstrap(F1, data = d, dist = "weibull", B = Bboot, cens = k$cens, tau = attr(d, "tau"),
                              starts = 1, quiet = TRUE, diagnostics = TRUE), silent = TRUE)
  if (inherits(b, "try-error")) return(c(events = sum(d$status)))
  sc <- tryCatch(latentcure:::.score_stat(b$fit$poisson), error = function(e) list(stat = NA, R = NA))
  dg <- b$diag; ok <- is.finite(b$stat); oks <- ok & is.finite(dg$score)
  c(events = sum(d$status), LRT = b$LRT, p_asym = b$p.asymptotic, p_boot = b$p.bootstrap, B_used = b$B,
    rho_hat = b$fit$rho, atb_obs = b$fit$rho_at_bound, R_obs = b$fit$efficient_fraction,
    score = sc$stat, p_score = if (is.finite(sc$stat)) pchisq(sc$stat, 1, lower.tail = FALSE) else NA,
    p_boot_score = if (is.finite(sc$stat) && any(oks)) (1 + sum(dg$score[oks] >= sc$stat)) / (sum(oks) + 1) else NA,
    p_boot_interior = if (any(ok & !dg$at_bound %in% TRUE)) (1 + sum(b$stat[ok & !dg$at_bound %in% TRUE] >= b$LRT)) /
      (sum(ok & !dg$at_bound %in% TRUE) + 1) else NA,
    boot_atb = mean(dg$at_bound[ok], na.rm = TRUE), boot_events = mean(dg$events[ok], na.rm = TRUE),
    boot_q95 = unname(quantile(b$stat[ok], 0.95)), boot_zero = mean(b$stat[ok] < 1e-8), boot_fail = mean(!ok))
}
rep_Z <- function(k) {
  d <- rcure(k$n, k$p0, k$rho, k$dist, 0, SIGMA, k$u_tau)
  out <- c(events = sum(d$status), LRT = NA, rho_hat = NA, atb = NA, score = NA, z = NA, R_score = NA)
  lt <- try(law_test(F1, data = d, dist = k$dist, starts = 3, quiet = TRUE), silent = TRUE)
  if (inherits(lt, "try-error")) return(out)
  sc <- tryCatch(latentcure:::.score_stat(lt$poisson), error = function(e) list(stat = NA, z = NA, R = NA))
  out[c("LRT", "rho_hat", "atb", "score", "z", "R_score")] <- c(lt$LRT, lt$rho, lt$rho_at_bound, sc$stat, sc$z, sc$R)
  out
}
REP <- list(N = rep_N, T = rep_T, Z = rep_Z)

run_task <- function(study, task, reps_override = NULL) {
  des <- design()[[study]]; tk <- tasks(des)[task, ]; k <- des[des$cell == tk$cell, ]
  idx <- if (is.null(reps_override)) tk$from:tk$to else tk$from + seq_len(reps_override) - 1
  res <- lapply(idx, function(r) { set.seed(20261224 + 100000 * match(study, names(REP)) + 10000 * k$cell + r)
    REP[[study]](k) })
  nm <- unique(unlist(lapply(res, names)))
  res <- do.call(rbind, lapply(res, function(v) setNames(v[nm], nm)))
  data.frame(study = study, k[rep(1, length(idx)), ], rep = idx, res, row.names = NULL, check.names = FALSE)
}

if (length(args) == 0 || args[1] == "setup") {
  des <- design()
  for (s in names(des)) { write.csv(des[[s]], sprintf("design3_%s.csv", s), row.names = FALSE)
    tk <- tasks(des[[s]]); write.csv(tk, sprintf("tasks3_%s.csv", s), row.names = FALSE)
    cat(sprintf("study %s: %d cells, %d array tasks  ->  sbatch --array=1-%d scripts/run_sim_NTZ.slurm %s\n",
                s, nrow(des[[s]]), nrow(tk), nrow(tk), s)) }
} else if (args[1] == "test") {
  cat("latentcure", as.character(packageVersion("latentcure")), "\n")
  des <- design()
  for (s in names(des)) { tk <- tasks(des[[s]])
    for (i in unique(c(1, nrow(tk)))) { tt <- system.time(o <- run_task(s, i, reps_override = if (s == "T") 1 else 3))
      cat(sprintf("study %s task %d (cell %d): %.1f s for %d reps, %d columns\n", s, i, tk$cell[i], tt[3], nrow(o), ncol(o))) } }
} else if (args[1] == "run") {
  study <- args[2]; task <- as.integer(args[3]); dir.create("results3", showWarnings = FALSE)
  o <- run_task(study, task)
  write.csv(o, sprintf("results3/%s_%04d.csv", study, task), row.names = FALSE)
  cat("done", study, task, nrow(o), "reps, latentcure", as.character(packageVersion("latentcure")), "\n")
}
