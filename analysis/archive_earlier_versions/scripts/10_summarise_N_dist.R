#!/usr/bin/env Rscript
# Distributional summaries for study N (sensitivity to the numerical range of log(1 + rho)).
# Reads results3/N_*.csv (one row per replicate) and writes summary3_N_dist.csv with, per cell and range:
#   absolute change in the dispersed-model cure fraction against the default range C:
#     median, 90th and 95th percentiles, proportion > 0.05 and > 0.10;
#   proportion of fits ending at a bound; coverage of the dispersed-model cloglog interval for interior
#   fits and for boundary fits; and the same for the Poisson-model interval (reference).
f <- list.files("results3", "^N_\\d+\\.csv$", full.names = TRUE)
stopifnot(length(f) > 0)
N <- do.call(rbind, lapply(f, read.csv))
cat("replicates read:", nrow(N), "\n")
cov <- function(lo, hi, p) { ok <- is.finite(lo) & is.finite(hi); if (!any(ok)) NA else mean(lo[ok] <= p & p <= hi[ok]) }
S <- do.call(rbind, lapply(split(N, N$cell), function(d) { k <- d[1, ]
  do.call(rbind, lapply(c("A", "B", "C", "D"), function(b) {
    p0b <- d[[paste0("p0_", b)]]; dlt <- abs(p0b - d$p0_C); dlt <- dlt[is.finite(dlt)]
    atb <- d[[paste0("atb_", b)]] == 1; lo <- d[[paste0("lo_", b)]]; hi <- d[[paste0("hi_", b)]]
    q <- if (length(dlt)) quantile(dlt, c(0.5, 0.9, 0.95)) else rep(NA, 3)
    data.frame(cell = k$cell, n = k$n, p0 = k$p0, u_tau = k$u_tau, rho = k$rho, bounds = b,
               reps = sum(is.finite(p0b)), at_bound = mean(atb, na.rm = TRUE),
               med_abs_dp0 = q[1], q90_abs_dp0 = q[2], q95_abs_dp0 = q[3],
               p_dp0_gt_005 = if (length(dlt)) mean(dlt > 0.05) else NA,
               p_dp0_gt_010 = if (length(dlt)) mean(dlt > 0.10) else NA,
               cover_nb_interior = cov(lo[!atb %in% TRUE], hi[!atb %in% TRUE], k$p0),
               cover_nb_bound = cov(lo[atb %in% TRUE], hi[atb %in% TRUE], k$p0),
               n_interior = sum(!atb %in% TRUE & is.finite(lo)), n_bound = sum(atb %in% TRUE & is.finite(lo)),
               cover_pois = cov(d$lo_pois, d$hi_pois, k$p0), row.names = NULL)
  })) }))
write.csv(S, "summary3_N_dist.csv", row.names = FALSE)
print(S[S$bounds != "C", c("cell", "n", "p0", "u_tau", "rho", "bounds", "med_abs_dp0", "q95_abs_dp0", "p_dp0_gt_010")], digits = 3)
cat("written summary3_N_dist.csv\n")
