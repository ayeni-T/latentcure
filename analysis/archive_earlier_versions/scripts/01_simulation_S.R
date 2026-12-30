#!/usr/bin/env Rscript
# Simulation study for the cure-model paper, run entirely with the latentcure package.
# Usage:  Rscript scripts/01_simulation_S.R <cell_id> [reps]   (cell_id = 1..160; reps default 5000)
#         Rscript scripts/01_simulation_S.R test                (3 cells x 20 reps, quick check)
#         Rscript scripts/01_simulation_S.R                     (writes design.csv)
# Output: results/cell_<id>.csv, one row per replicate.
suppressPackageStartupMessages(library(latentcure))
args <- commandArgs(trailingOnly = TRUE)
TEST <- length(args) > 0 && args[1] == "test"

## ---------------- design (160 cells) ----------------
mk <- function(study, n, p0, u, rho, true_lat, fit_lat)
  expand.grid(study = study, n = n, p0 = p0, u_tau = u, rho = rho,
              true_lat = true_lat, fit_lat = fit_lat, stringsAsFactors = FALSE)
N <- c(50, 100, 200, 500, 1000)
design <- rbind(
  mk("S1", N, c(0.2, 0.5), c(0.8, 0.9, 0.95, 1), c(0, 1), "weibull", "weibull"),      # cure fraction, follow-up, size
  mk("S2", N, c(0.2, 0.5), c(0.9, 1), c(0.5, 2), "weibull", "weibull"),               # power of the rho test
  mk("S4", N, c(0.2, 0.5), c(0.9, 1), 0, "lognormal", "weibull"),                     # misspecified latency
  mk("S4", N, c(0.2, 0.5), c(0.9, 1), 0, "lognormal", "lognormal"))                   # control: correct latency
design$cell <- seq_len(nrow(design))
SIGMA <- 1 / 1.5                                  # latency scale on the log-time scale (Weibull shape 1.5)

one_rep <- function(cfg) {
  dat <- rcure(cfg$n, cfg$p0, cfg$rho, cfg$true_lat, mu = 0, sigma = SIGMA, u_tau = cfg$u_tau)
  out <- c(events = sum(dat$status), p0_pois = NA, se_pois = NA, p0_work = NA, se_work = NA,
           rho_hat = NA, se_r = NA, LRT = NA, R_obs = NA, conv0 = 1, conv1 = 1)
  f0 <- try(fit_cure(survival::Surv(time, status) ~ 1, data = dat, dist = cfg$fit_lat, law = "poisson", starts = 3), silent = TRUE)
  f1 <- try(fit_cure(survival::Surv(time, status) ~ 1, data = dat, dist = cfg$fit_lat, law = "nb", starts = 3), silent = TRUE)
  if (!inherits(f0, "try-error")) { a <- cure_fraction(f0); out[c("p0_pois", "se_pois", "conv0")] <- c(a$p0, a$se, f0$convergence) }
  if (!inherits(f1, "try-error")) {
    b <- cure_fraction(f1); out[c("p0_work", "se_work", "conv1")] <- c(b$p0, b$se, f1$convergence)
    out["rho_hat"] <- f1$rho; out["se_r"] <- sqrt(max(f1$vcov[1, 1], 0))
    out["R_obs"] <- tryCatch(efficient_fraction(f1), error = function(e) NA)
  }
  if (!inherits(f0, "try-error") && !inherits(f1, "try-error")) out["LRT"] <- 2 * (f1$loglik - f0$loglik)
  out
}

run_cell <- function(id, reps) {
  cfg <- design[id, ]; set.seed(20261221 + id)
  out <- t(vapply(seq_len(reps), function(r) one_rep(cfg), numeric(11)))
  out <- data.frame(cfg[rep(1, reps), ], rep = seq_len(reps), out, row.names = NULL)
  dir.create("results", showWarnings = FALSE)
  write.csv(out, sprintf("results/cell_%03d.csv", id), row.names = FALSE)
  invisible(out)
}

if (TEST) {
  cat("latentcure", as.character(packageVersion("latentcure")), "\n")
  for (id in c(1, 81, 121)) { tt <- system.time(o <- run_cell(id, 20))
    cat(sprintf("cell %d  %.1f s  mean p0_pois %.3f  mean LRT %.2f\n", id, tt[3], mean(o$p0_pois, na.rm = TRUE), mean(o$LRT, na.rm = TRUE))) }
} else if (length(args) >= 1) {
  id <- as.integer(args[1]); reps <- if (length(args) >= 2) as.integer(args[2]) else 5000
  run_cell(id, reps)
} else write.csv(design, "design.csv", row.names = FALSE)
