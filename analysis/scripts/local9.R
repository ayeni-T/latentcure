#!/usr/bin/env Rscript
## Round-7 local analyses, part 3 (latentcure 0.4.2): two items computed from existing results.
##  (h) Zhao: cutoffs 0.70-1.00 for the number of defined bootstrap score statistics, from the study-T replicates of round 6
##  (j) Nadarajah, Theorem 3: efficient fraction R_K of the latent-count parameter in the compounded model (no cure)
##      under administrative censoring at G^{-1}(u_tau), Weibull, lognormal and log-logistic latency.
## Usage: Rscript local9.R <round6 results6 folder> <outdir>
suppressPackageStartupMessages(library(latentcure)); stopifnot(as.character(packageVersion("latentcure")) == "0.4.2")
a <- commandArgs(TRUE); dir.create(a[2], FALSE, TRUE); out <- function(x) file.path(a[2], x)

## (h) a replicate is inconclusive when the observed score statistic is undefined or fewer than c * B bootstrap
##     statistics are defined (B = 499); rejection rates of the 5% bootstrap score test among the others.
T <- do.call(rbind, lapply(sort(list.files(a[1], "^T_.*\\.csv$", full.names = TRUE)), read.csv))
H <- do.call(rbind, lapply(split(T, T$cell), function(d) do.call(rbind, lapply(c(0.7, 0.8, 0.9, 0.95, 1), function(cu) {
  keep <- !is.na(d$B_score_defined) & d$B_score_defined >= cu * 499 & is.finite(d$score); rej <- d$p_boot_score < 0.05
  data.frame(cell = d$cell[1], n = d$n[1], p0 = d$p0[1], cens = d$cens[1], cutoff = cu, reps = nrow(d), inconclusive = 1 - mean(keep),
             reject_cond = if (any(keep)) mean(rej[keep]) else NA, reject_uncond = mean(rej & keep, na.rm = TRUE), n_kept = sum(keep)) }))))
write.csv(H, out("cutoff_T.csv"), row.names = FALSE); print(H[H$cutoff == 0.8, ], digits = 3)
print(tapply(T$B_score_defined, T$n, quantile, c(0.01, 0.05, 0.1, 0.5), na.rm = TRUE))

## (j) compounded model, Theorem 3 (eq. 14): I_K = int a a^T K g dt with a = (k S, d log h / d eta), S = 1 - G;
##     on the z scale a = (1 - G, b(z), z b(z) - 1) with b = s - f0/S0 (log-hazard derivatives; k and sigma cancel in R_K),
##     weight g(z) K(z), K = 1{u <= u_tau}.
RK <- function(dist, u_tau) { L <- latentcure:::.lat(dist); zt <- if (u_tau >= 1) L$zlim[2] else L$q(u_tau)
  lS <- switch(dist, weibull = function(z) -exp(z), lognormal = function(z) pnorm(z, lower.tail = FALSE, log.p = TRUE),
               loglogistic = function(z) plogis(z, lower.tail = FALSE, log.p = TRUE))
  aa <- function(z) { b <- L$psi(z) - exp(L$lf(z) - lS(z))    # d log h / d(mu, log sigma), times sigma
    rbind(exp(lS(z)), b, z * b - 1) }
  I <- matrix(0, 3, 3)
  for (i in 1:3) for (j in i:3) I[i, j] <- I[j, i] <- integrate(function(z) { A <- aa(z); A[i, ] * A[j, ] * exp(L$lf(z)) },
    L$zlim[1], zt, subdivisions = 2000L, rel.tol = 1e-10, stop.on.error = FALSE)$value
  (I[1, 1] - drop(I[1, -1] %*% solve(I[-1, -1], I[-1, 1]))) / I[1, 1] }
J <- do.call(rbind, lapply(c("weibull", "lognormal", "loglogistic"), function(d)
  data.frame(latency = d, u_tau = c(0.5, 0.7, 0.8, 0.9, 0.95, 1), R_K = sapply(c(0.5, 0.7, 0.8, 0.9, 0.95, 1), function(u) RK(d, u)))))
write.csv(J, out("RK_compounded.csv"), row.names = FALSE); print(J, digits = 4)
