#!/usr/bin/env Rscript
# Summarise results/cell_*.csv and compare with the asymptotic theory computed by latentcure.
# Usage: Rscript scripts/02_summarise_S.R      -> sim_summary.csv
suppressPackageStartupMessages(library(latentcure))
files <- list.files("results", pattern = "^cell_\\d+\\.csv$", full.names = TRUE)
X <- do.call(rbind, lapply(files, read.csv))

## asymptotic SD per patient of the cure fraction (Poisson fit, dispersed fit) and power of the rho test
theory <- function(k) {
  if (k$true_lat != "weibull" || k$fit_lat != "weibull") return(c(sd_pois = NA, sd_work = NA, power = NA))
  sp <- followup_inflation(k$p0, k$u_tau, "weibull", "poisson")$sd_per_patient
  sw <- followup_inflation(k$p0, k$u_tau, "weibull", "nb")$sd_per_patient
  pw <- if (k$rho != 0) law_test_power(k$rho, k$n, k$p0, k$u_tau, "weibull")$power else NA
  c(sd_pois = sp, sd_work = sw, power = pw)
}

key <- unique(X[, c("study", "n", "p0", "u_tau", "rho", "true_lat", "fit_lat", "cell")])
S <- do.call(rbind, lapply(seq_len(nrow(key)), function(i) {
  k <- key[i, ]; d <- X[X$cell == k$cell, ]; tot <- nrow(d)
  d <- d[d$conv0 == 0 & d$conv1 == 0 & is.finite(d$se_pois) & is.finite(d$LRT), ]; R <- nrow(d)
  cov <- function(p, se) mean(abs(p - k$p0) <= qnorm(0.975) * se, na.rm = TRUE)
  th <- theory(k); rej <- mean(d$LRT > qchisq(0.95, 1))
  data.frame(k, reps = R, conv_rate = R / tot, mean_events = mean(d$events),
    bias_pois = mean(d$p0_pois) - k$p0, sd_pois = sd(d$p0_pois), mse_pois = mean(d$se_pois, na.rm = TRUE),
    cov_pois = cov(d$p0_pois, d$se_pois),
    bias_work = mean(d$p0_work, na.rm = TRUE) - k$p0, sd_work = sd(d$p0_work, na.rm = TRUE),
    mse_work = mean(d$se_work, na.rm = TRUE), cov_work = cov(d$p0_work, d$se_work),
    sd_asym_pois = th[["sd_pois"]] / sqrt(k$n), sd_asym_work = th[["sd_work"]] / sqrt(k$n),
    reject_rho = rej, mcse_reject = sqrt(rej * (1 - rej) / R), power_asym = th[["power"]],
    R_obs_median = median(d$R_obs, na.rm = TRUE), row.names = NULL)
}))
## empirical follow-up inflation: SD at u_tau over SD at u_tau = 1 (same study, n, p0, rho, latencies)
ref <- S[S$u_tau == 1, c("study", "n", "p0", "rho", "true_lat", "fit_lat", "sd_pois", "sd_asym_pois")]
names(ref)[7:8] <- c("sd_pois_full", "sd_asym_full")
S <- merge(S, ref, all.x = TRUE)
S$IF_emp <- S$sd_pois / S$sd_pois_full
S$IF_asym <- S$sd_asym_pois / S$sd_asym_full
S <- S[order(S$cell), ]
write.csv(S, "sim_summary.csv", row.names = FALSE)
cat("cells summarised:", nrow(S), "\n")
