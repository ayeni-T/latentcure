#!/usr/bin/env Rscript
# Summarise results3/<STUDY>_*.csv -> summary3_N.csv, summary3_T.csv, summary3_Z.csv
# Rates carry Monte Carlo standard errors (mcse_*).
rd <- function(s) { f <- list.files("results3", sprintf("^%s_\\d+\\.csv$", s), full.names = TRUE)
  if (!length(f)) return(NULL); do.call(rbind, lapply(f, read.csv)) }
rate <- function(x) { x <- x[is.finite(x)]; if (!length(x)) return(c(NA, NA, 0)); p <- mean(x)
  c(p, sqrt(p * (1 - p) / length(x)), length(x)) }
crit <- qchisq(0.95, 1)

## N: bounds sensitivity (one row per cell and bound setting; differences are against the current setting C)
N <- rd("N")
if (!is.null(N)) {
  S <- do.call(rbind, lapply(split(N, N$cell), function(d) { k <- d[1, ]
    do.call(rbind, lapply(c("A", "B", "C", "D"), function(b) {
      L <- d[[paste0("LRT_", b)]]; LC <- d$LRT_C; r <- rate(as.numeric(L > crit))
      p0 <- d[[paste0("p0_", b)]]; cov <- rate(as.numeric(d[[paste0("lo_", b)]] <= k$p0 & k$p0 <= d[[paste0("hi_", b)]]))
      ok <- is.finite(L) & is.finite(LC)
      data.frame(k[, c("cell", "n", "p0", "u_tau", "rho")], bounds = b, reps = r[3], reject = r[1], mcse_reject = r[2],
                 at_bound = mean(d[[paste0("atb_", b)]] == 1, na.rm = TRUE),
                 median_rho = median(d[[paste0("rho_", b)]], na.rm = TRUE),
                 q99_rho = unname(quantile(d[[paste0("rho_", b)]], 0.99, na.rm = TRUE)),
                 max_abs_dll_vs_C = max(abs(d[[paste0("ll1_", b)]] - d$ll1_C)[ok], na.rm = TRUE),
                 decision_differs_vs_C = mean((L[ok] > crit) != (LC[ok] > crit)),
                 mean_p0_nb = mean(p0, na.rm = TRUE), max_abs_dp0_vs_C = max(abs(p0 - d$p0_C), na.rm = TRUE),
                 cover_cloglog_nb = cov[1])
    })) }))
  write.csv(S, "summary3_N.csv", row.names = FALSE); cat("N:", nrow(S), "rows\n")
}

## T: bootstrap diagnostics
T <- rd("T")
if (!is.null(T)) {
  S <- do.call(rbind, lapply(split(T, T$cell), function(d) { k <- d[1, ]
    a <- rate(as.numeric(d$p_asym <= 0.05)); bt <- rate(as.numeric(d$p_boot <= 0.05))
    sc <- rate(as.numeric(d$p_score <= 0.05)); bs <- rate(as.numeric(d$p_boot_score <= 0.05))
    bi <- rate(as.numeric(d$p_boot_interior <= 0.05))
    ob <- d$atb_obs == 1
    data.frame(k[, c("cell", "n", "p0", "cens")], reps = nrow(d), mean_events = mean(d$events),
               size_asym = a[1], mcse_asym = a[2], size_boot = bt[1], mcse_boot = bt[2],
               size_score = sc[1], mcse_score = sc[2], size_boot_score = bs[1], mcse_boot_score = bs[2],
               size_boot_interior = bi[1],
               obs_at_bound = mean(ob, na.rm = TRUE),
               size_boot_obs_interior = mean(d$p_boot[!ob] <= 0.05, na.rm = TRUE),
               size_boot_obs_bound = mean(d$p_boot[ob] <= 0.05, na.rm = TRUE),
               boot_at_bound = mean(d$boot_atb, na.rm = TRUE), boot_zero = mean(d$boot_zero, na.rm = TRUE),
               boot_fail = mean(d$boot_fail, na.rm = TRUE), median_boot_q95 = median(d$boot_q95, na.rm = TRUE),
               boot_events_ratio = mean(d$boot_events / d$events, na.rm = TRUE),
               score_na = mean(!is.finite(d$score)))
  }))
  write.csv(S, "summary3_T.csv", row.names = FALSE); cat("T:", nrow(S), "rows\n")
}

## Z: efficient-score test against the likelihood-ratio test
Z <- rd("Z")
if (!is.null(Z)) {
  S <- do.call(rbind, lapply(split(Z, Z$cell), function(d) { k <- d[1, ]
    l <- rate(as.numeric(d$LRT > crit)); s <- rate(as.numeric(d$score > crit)); ok <- is.finite(d$LRT) & is.finite(d$score)
    data.frame(k[, c("cell", "n", "p0", "u_tau", "rho", "dist")], reps = nrow(d), mean_events = mean(d$events),
               reject_LRT = l[1], mcse_LRT = l[2], reject_score = s[1], mcse_score = s[2],
               score_na = mean(!is.finite(d$score)), agree = mean((d$LRT[ok] > crit) == (d$score[ok] > crit)),
               cor_stat = if (sum(ok) > 2) cor(d$LRT[ok], d$score[ok]) else NA,
               median_R_score = median(d$R_score, na.rm = TRUE), at_bound = mean(d$atb == 1, na.rm = TRUE))
  }))
  write.csv(S, "summary3_Z.csv", row.names = FALSE); cat("Z:", nrow(S), "rows\n")
}
