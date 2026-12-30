#!/usr/bin/env Rscript
## Targeted validation of latentcure 0.4.1 against 0.4.0 in studies N, T and Z (fourth-round review, R11).
## Re-runs selected round-3 tasks under 0.4.1 with the same per-replicate seeds, so every replicate uses the
## same simulated data set as the stored 0.4.0 result in results3/.
##   N: all 16 cells, 2000 replicates (numerical ranges A-D, boundary fits)
##   T: all 8 cells, first 500 replicates (bootstrap reference distributions, boundary resamples)
##   Z: the 16 cells with u_tau = 0.8 or log-logistic latency, 2000 replicates (weak or singular information)
## Usage:  Rscript scripts/15_val041_NTZ.R setup            -> val_tasks.csv (prints the array size)
##         Rscript scripts/15_val041_NTZ.R test             -> one short task per study, with timings
##         Rscript scripts/15_val041_NTZ.R run <ARRAY_ID>   -> results41/<STUDY>_<TASK>.csv
## Run with R_LIBS pointing to the 0.4.1 library.
src <- "scripts/08_simulation_NTZ.R"
ex <- parse(src); for (e in ex[-length(ex)]) eval(e, globalenv())     # function definitions of the round-3 script
stopifnot(as.character(packageVersion("latentcure")) == "0.4.1")
## rep_T as in round 3, with the number of bootstrap samples whose score statistic is defined (for R15)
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
    boot_q95 = unname(quantile(b$stat[ok], 0.95)), boot_zero = mean(b$stat[ok] < 1e-8), boot_fail = mean(!ok),
    B_score = sum(oks))
}
REP <- list(N = rep_N, T = rep_T, Z = rep_Z)

val_tasks <- function() {
  des <- design()
  sel <- list(N = des$N$cell, T = des$T$cell,
              Z = des$Z$cell[des$Z$u_tau == 0.8 | des$Z$dist == "loglogistic"])
  maxrep <- c(N = 2000, T = 500, Z = 2000)
  do.call(rbind, lapply(names(sel), function(s) { tk <- tasks(des[[s]]); tk$task <- seq_len(nrow(tk))
    tk <- tk[tk$cell %in% sel[[s]] & tk$to <= maxrep[[s]], ]; data.frame(study = s, tk) }))
}
a <- commandArgs(trailingOnly = TRUE)
if (length(a) == 0 || a[1] == "setup") {
  vt <- val_tasks(); write.csv(vt, "val_tasks.csv", row.names = FALSE)
  print(table(vt$study)); cat(sprintf("-> sbatch --array=1-%d scripts/run_val041_NTZ.slurm\n", nrow(vt)))
} else if (a[1] == "test") {
  cat("latentcure", as.character(packageVersion("latentcure")), "\n")
  vt <- val_tasks()
  for (s in c("N", "T", "Z")) { i <- which(vt$study == s)[1]
    tt <- system.time(o <- run_task(s, vt$task[i], reps_override = if (s == "T") 1 else 3))
    cat(sprintf("study %s task %d: %.1f s for %d reps\n", s, vt$task[i], tt[3], nrow(o))) }
} else if (a[1] == "run") {
  vt <- read.csv("val_tasks.csv"); r <- vt[as.integer(a[2]), ]; dir.create("results41", showWarnings = FALSE)
  o <- run_task(r$study, r$task)
  write.csv(o, sprintf("results41/%s_%04d.csv", r$study, r$task), row.names = FALSE)
  cat("done", r$study, r$task, nrow(o), "reps, latentcure", as.character(packageVersion("latentcure")), "\n")
}
