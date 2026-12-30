#!/usr/bin/env Rscript
## Round 6: every simulation study of the paper re-run under latentcure 0.4.2 (one version for all tables).
## The designs, fitting calls and seeds are those of the original drivers, so each replicate uses the same
## simulated data set as before and old and new results can be compared pair by pair (compare6.R):
##   S1, S2, S3  from sim_cure.R          seed 20261221 + cell, replicates drawn in sequence within a cell
##   D, L, B, X  from sim2_cure.R         seed 20261222 + 1e5 * (1, 2, 3, 4) + 1e4 * cell + replicate
##   N, T, Z     from round3/sim3_cure.R  seed 20261224 + 1e5 * (1, 2, 3)    + 1e4 * cell + replicate
## (Study S3 was called S4 in sim_cure.R.)  Added outputs only: interval limits, bound flags, log-likelihoods
## and the efficient-score statistic at the Poisson fit; none of them draws random numbers.
## Usage:
##   Rscript sim6.R setup                 -> design6_<STUDY>.csv, tasks6_<STUDY>.csv and the sbatch lines
##   Rscript sim6.R test                  -> a few replicates of every study, with timings
##   Rscript sim6.R run <STUDY> <TASK>    -> results6/<STUDY>_<TASK>.csv, one row per replicate
suppressPackageStartupMessages(library(latentcure))
VERSION <- Sys.getenv("LC_VERSION", "0.4.2"); stopifnot(as.character(packageVersion("latentcure")) == VERSION)
args <- commandArgs(trailingOnly = TRUE)
SIGMA <- 1 / 1.5; Bboot <- 499
BOUNDS <- list(A = c(-7, 8), B = c(-9, 10), C = c(-9, 12), D = c(-12, 15))
F1 <- survival::Surv(time, status) ~ 1
score_at <- function(f0) tryCatch(latentcure:::.score_stat(f0), error = function(e) list(stat = NA, z = NA, R = NA))

## ---------------- designs (unchanged) ----------------
design <- function() {
  mk <- function(study, n, p0, u, rho, true_lat, fit_lat)
    expand.grid(study = study, n = n, p0 = p0, u_tau = u, rho = rho, true_lat = true_lat, fit_lat = fit_lat,
                stringsAsFactors = FALSE)
  NN <- c(50, 100, 200, 500, 1000)
  S <- rbind(mk("S1", NN, c(0.2, 0.5), c(0.8, 0.9, 0.95, 1), c(0, 1), "weibull", "weibull"),
             mk("S2", NN, c(0.2, 0.5), c(0.9, 1), c(0.5, 2), "weibull", "weibull"),
             mk("S3", NN, c(0.2, 0.5), c(0.9, 1), 0, "lognormal", "weibull"),
             mk("S3", NN, c(0.2, 0.5), c(0.9, 1), 0, "lognormal", "lognormal"))
  S$cell_old <- seq_len(nrow(S)); S$reps <- 5000; S$chunk <- 5000          # one task per cell (sequential seeds)
  D <- expand.grid(p00 = c(0.2, 0.4), delta = c(0.10, 0.15), power = c(0.8, 0.9), u_tau = c(0.8, 0.9, 1),
                   law = c("poisson", "nb"), stringsAsFactors = FALSE)
  D0 <- expand.grid(p00 = c(0.2, 0.4), delta = 0, power = 0.8, u_tau = c(0.8, 0.9, 1), law = c("poisson", "nb"),
                    stringsAsFactors = FALSE)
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
  mx <- function(sc, true_lat, fit_lat, law, cens, p0) expand.grid(scenario = sc, n = c(50, 200, 1000), p0 = p0,
    u_tau = c(0.9, 1), true_lat = true_lat, fit_lat = fit_lat, law = law, cens = cens, stringsAsFactors = FALSE)
  X <- rbind(mx("loglogistic", "loglogistic", "loglogistic", "working", "admin", c(0.2, 0.5)),
             mx("high_cure", "weibull", "weibull", "working", "admin", c(0.7, 0.9)),
             mx("random_cens", "weibull", "weibull", "working", "uniform", c(0.2, 0.5)),
             mx("binomial_count", "weibull", "weibull", "binomial", "admin", c(0.2, 0.5)),
             mx("gengamma_fit", "lognormal", "gengamma", "working", "admin", c(0.2, 0.5)))
  X$reps <- 5000; X$chunk <- 1250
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
  lst <- list(S = S, D = D, L = L, B = B, X = X, N = N, T = T, Z = Z)
  lapply(lst, function(d) { d$cell <- seq_len(nrow(d)); d })
}
tasks <- function(d) do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
  k <- ceiling(d$reps[i] / d$chunk[i])
  data.frame(cell = d$cell[i], chunk = seq_len(k), from = (seq_len(k) - 1) * d$chunk[i] + 1,
             to = pmin(seq_len(k) * d$chunk[i], d$reps[i]))
}))
## seed families of the original drivers
SEED2 <- c(D = 1, L = 2, B = 3, X = 4)            # sim2_cure.R: match(study, names(REP))
SEED3 <- c(N = 1, T = 2, Z = 3)                   # sim3_cure.R

## ---------------- one replicate per study ----------------
rep_S <- function(cfg) {                          # sim_cure.R one_rep(), same fits, extra outputs
  dat <- rcure(cfg$n, cfg$p0, cfg$rho, cfg$true_lat, mu = 0, sigma = SIGMA, u_tau = cfg$u_tau)
  out <- c(events = sum(dat$status), p0_pois = NA, se_pois = NA, lo_pois = NA, hi_pois = NA,
           p0_work = NA, se_work = NA, lo_work = NA, hi_work = NA, rho_hat = NA, se_r = NA, atb = NA,
           ll0 = NA, ll1 = NA, LRT = NA, R_obs = NA, score = NA, R_score = NA, conv0 = 1, conv1 = 1)
  f0 <- try(fit_cure(F1, data = dat, dist = cfg$fit_lat, law = "poisson", starts = 3), silent = TRUE)
  f1 <- try(fit_cure(F1, data = dat, dist = cfg$fit_lat, law = "nb", starts = 3), silent = TRUE)
  if (!inherits(f0, "try-error")) { a <- cure_fraction(f0)
    out[c("p0_pois", "se_pois", "lo_pois", "hi_pois", "conv0", "ll0")] <- c(a$p0, a$se, a$lower, a$upper, f0$convergence, f0$loglik)
    sc <- score_at(f0); out[c("score", "R_score")] <- c(sc$stat, sc$R) }
  if (!inherits(f1, "try-error")) { b <- cure_fraction(f1)
    out[c("p0_work", "se_work", "lo_work", "hi_work", "conv1", "ll1")] <- c(b$p0, b$se, b$lower, b$upper, f1$convergence, f1$loglik)
    out["rho_hat"] <- f1$rho; out["se_r"] <- sqrt(max(f1$vcov[1, 1], 0)); out["atb"] <- as.numeric(isTRUE(f1$rho_at_bound))
    out["R_obs"] <- tryCatch(efficient_fraction(f1), error = function(e) NA) }
  if (!inherits(f0, "try-error") && !inherits(f1, "try-error")) out["LRT"] <- 2 * (f1$loglik - f0$loglik)
  out
}
fit2 <- function(d, dist, starts = 3) {           # sim2_cure.R fit2()
  f0 <- try(fit_cure(F1, data = d, dist = dist, law = "poisson", starts = starts), silent = TRUE)
  f1 <- if (inherits(f0, "try-error")) f0 else
    try(fit_cure(F1, data = d, dist = dist, law = "nb", starts = starts, init = c(0.01, f0$par)), silent = TRUE)
  list(f0 = f0, f1 = f1)
}
single_out <- function(ff, d) {                   # sim2_cure.R single_out(), extra outputs
  out <- c(events = sum(d$status), p0_pois = NA, se_pois = NA, lo_pois = NA, hi_pois = NA, p0_work = NA, se_work = NA,
           lo_work = NA, hi_work = NA, rho_hat = NA, atb = NA, ll0 = NA, ll1 = NA, LRT = NA, R_obs = NA,
           score = NA, R_score = NA, conv0 = NA, conv1 = NA)
  if (!inherits(ff$f0, "try-error")) { a <- cure_fraction(ff$f0)
    out[c("p0_pois", "se_pois", "lo_pois", "hi_pois", "conv0", "ll0")] <- c(a$p0, a$se, a$lower, a$upper, ff$f0$convergence, ff$f0$loglik)
    sc <- score_at(ff$f0); out[c("score", "R_score")] <- c(sc$stat, sc$R) }
  if (!inherits(ff$f1, "try-error")) { b <- cure_fraction(ff$f1)
    out[c("p0_work", "se_work", "lo_work", "hi_work", "conv1", "rho_hat", "ll1")] <-
      c(b$p0, b$se, b$lower, b$upper, ff$f1$convergence, ff$f1$rho, ff$f1$loglik)
    out["atb"] <- as.numeric(isTRUE(ff$f1$rho_at_bound))
    out["R_obs"] <- tryCatch(efficient_fraction(ff$f1), error = function(e) NA) }
  if (!inherits(ff$f0, "try-error") && !inherits(ff$f1, "try-error")) out["LRT"] <- max(2 * (ff$f1$loglik - ff$f0$loglik), 0)
  out
}
rep_D <- function(k) {                            # sim2_cure.R rep_D(), arm SEs kept
  n1 <- ceiling(k$n / 2); n0 <- k$n - n1; p01 <- k$p00 + k$delta
  est <- function(nn, p0) { d <- rcure(nn, p0, 0, "weibull", 0, SIGMA, k$u_tau)
    f <- try(fit_cure(F1, data = d, law = k$law, starts = 2), silent = TRUE)
    if (inherits(f, "try-error")) c(NA, NA, 1) else { a <- cure_fraction(f); c(a$p0, a$se, f$convergence) } }
  a0 <- est(n0, k$p00); a1 <- est(n1, p01); dif <- a1[1] - a0[1]; se <- sqrt(a0[2]^2 + a1[2]^2)
  c(p0_ctrl = a0[1], p0_trt = a1[1], se_ctrl = a0[2], se_trt = a1[2], diff = dif, se = se,
    reject = as.numeric(abs(dif / se) > qnorm(0.975)), cover = as.numeric(abs(dif - k$delta) <= qnorm(0.975) * se),
    conv = max(a0[3], a1[3]))
}
rep_L <- function(k) { d <- rcure(k$n, k$p0, k$rho, "weibull", 0, SIGMA, k$u_tau); single_out(fit2(d, "weibull", 2), d) }
rep_B <- function(k) {
  d <- rcure(k$n, k$p0, k$rho, "weibull", 0, SIGMA, k$u_tau)
  b <- try(law_test_bootstrap(F1, data = d, dist = "weibull", B = Bboot, cens = "fixed", tau = attr(d, "tau"),
                              starts = 1, quiet = TRUE), silent = TRUE)
  if (inherits(b, "try-error")) c(events = sum(d$status), LRT = NA, p_asym = NA, p_boot = NA, B_used = 0) else
    c(events = sum(d$status), LRT = b$LRT, p_asym = b$p.asymptotic, p_boot = b$p.bootstrap, B_used = b$B)
}
rep_X <- function(k) {
  d <- rcure(k$n, k$p0, 0, k$true_lat, 0, SIGMA, k$u_tau, law = k$law, m = 5, cens = k$cens)
  single_out(fit2(d, k$fit_lat, if (k$fit_lat == "gengamma") 4 else 3), d)
}
rep_N <- function(k) {                            # sim3_cure.R rep_N()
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
rep_T <- function(k) {                            # sim3_cure.R rep_T()
  d <- rcure(k$n, k$p0, k$rho, "weibull", 0, SIGMA, k$u_tau)
  b <- try(law_test_bootstrap(F1, data = d, dist = "weibull", B = Bboot, cens = k$cens, tau = attr(d, "tau"),
                              starts = 1, quiet = TRUE, diagnostics = TRUE), silent = TRUE)
  if (inherits(b, "try-error")) return(c(events = sum(d$status)))
  sc <- score_at(b$fit$poisson)
  dg <- b$diag; ok <- is.finite(b$stat); oks <- ok & is.finite(dg$score)
  c(events = sum(d$status), LRT = b$LRT, p_asym = b$p.asymptotic, p_boot = b$p.bootstrap, B_used = b$B,
    rho_hat = b$fit$rho, atb_obs = b$fit$rho_at_bound, R_obs = b$fit$efficient_fraction,
    score = sc$stat, R_score = sc$R, p_score = if (is.finite(sc$stat)) pchisq(sc$stat, 1, lower.tail = FALSE) else NA,
    p_boot_score = if (is.finite(sc$stat) && any(oks)) (1 + sum(dg$score[oks] >= sc$stat)) / (sum(oks) + 1) else NA,
    B_score_defined = sum(oks),
    p_boot_interior = if (any(ok & !dg$at_bound %in% TRUE)) (1 + sum(b$stat[ok & !dg$at_bound %in% TRUE] >= b$LRT)) /
      (sum(ok & !dg$at_bound %in% TRUE) + 1) else NA,
    boot_atb = mean(dg$at_bound[ok], na.rm = TRUE), boot_events = mean(dg$events[ok], na.rm = TRUE),
    boot_q95 = unname(quantile(b$stat[ok], 0.95)), boot_zero = mean(b$stat[ok] < 1e-8), boot_fail = mean(!ok))
}
rep_Z <- function(k) {                            # sim3_cure.R rep_Z()
  d <- rcure(k$n, k$p0, k$rho, k$dist, 0, SIGMA, k$u_tau)
  out <- c(events = sum(d$status), LRT = NA, rho_hat = NA, atb = NA, score = NA, z = NA, R_score = NA, R_obs = NA)
  lt <- try(law_test(F1, data = d, dist = k$dist, starts = 3, quiet = TRUE), silent = TRUE)
  if (inherits(lt, "try-error")) return(out)
  sc <- score_at(lt$poisson)
  out[c("LRT", "rho_hat", "atb", "score", "z", "R_score", "R_obs")] <-
    c(lt$LRT, lt$rho, lt$rho_at_bound, sc$stat, sc$z, sc$R, lt$efficient_fraction)
  out
}
REP <- list(D = rep_D, L = rep_L, B = rep_B, X = rep_X, N = rep_N, T = rep_T, Z = rep_Z)

## ---------------- tasks ----------------
bind_rows <- function(res) { nm <- unique(unlist(lapply(res, names)))
  do.call(rbind, lapply(res, function(v) setNames(v[nm], nm))) }
run_task <- function(study, task, reps_override = NULL) {
  des <- design()[[study]]; tk <- tasks(des)[task, ]; k <- des[des$cell == tk$cell, ]
  idx <- if (is.null(reps_override)) tk$from:tk$to else tk$from + seq_len(reps_override) - 1
  if (study == "S") {                             # sequential stream within the cell, as in sim_cure.R
    set.seed(20261221 + k$cell_old)
    res <- lapply(idx, function(r) rep_S(k))
  } else {
    base <- if (study %in% names(SEED2)) 20261222 + 100000 * SEED2[[study]] else 20261224 + 100000 * SEED3[[study]]
    res <- lapply(idx, function(r) { set.seed(base + 10000 * k$cell + r); REP[[study]](k) })
  }
  data.frame(k[rep(1, length(idx)), ], rep = idx, bind_rows(res), row.names = NULL, check.names = FALSE)
}

if (length(args) == 0 || args[1] == "setup") {
  des <- design(); tl <- c(S = "02:00:00", D = "02:00:00", L = "02:00:00", B = "06:00:00", X = "04:00:00",
                           N = "04:00:00", T = "08:00:00", Z = "04:00:00")
  for (s in names(des)) { write.csv(des[[s]], sprintf("design6_%s.csv", s), row.names = FALSE)
    tk <- tasks(des[[s]]); write.csv(tk, sprintf("tasks6_%s.csv", s), row.names = FALSE)
    cat(sprintf("sbatch --array=1-%d%%150 --time=%s run_sim6.slurm %s     # %d cells\n",
                nrow(tk), tl[[s]], s, nrow(des[[s]]))) }
} else if (args[1] == "test") {
  cat("latentcure", as.character(packageVersion("latentcure")), "\n")
  des <- design()
  for (s in names(des)) { tk <- tasks(des[[s]])
    for (i in unique(c(1, nrow(tk)))) { tt <- system.time(o <- run_task(s, i, reps_override = if (s %in% c("B", "T")) 1 else 3))
      cat(sprintf("study %s task %d (cell %d): %.1f s for %d reps, %d columns\n", s, i, tk$cell[i], tt[3], nrow(o), ncol(o))) } }
} else if (args[1] == "run") {
  study <- args[2]; task <- as.integer(args[3]); dir.create("results6", showWarnings = FALSE)
  o <- run_task(study, task)
  write.csv(o, sprintf("results6/%s_%04d.csv", study, task), row.names = FALSE)
  cat("done", study, task, nrow(o), "reps, latentcure", as.character(packageVersion("latentcure")), "\n")
}
