#!/usr/bin/env Rscript
# Summarise results2/<STUDY>_*.csv  ->  summary_D.csv, summary_L.csv, summary_B.csv, summary_X.csv
# Every rate is reported with its Monte Carlo standard error (mcse_*).
suppressPackageStartupMessages(library(latentcure))
rd <- function(s) { f <- list.files("results2", sprintf("^%s_\\d+\\.csv$", s), full.names = TRUE)
  if (!length(f)) return(NULL); do.call(rbind, lapply(f, read.csv)) }
rate <- function(x) { x <- x[is.finite(x)]; p <- mean(x); c(p, sqrt(p * (1 - p) / length(x))) }
z <- qnorm(0.975)

## D: two-arm design
D <- rd("D")
if (!is.null(D)) {
  S <- do.call(rbind, lapply(split(D, D$cell), function(d) { k <- d[1, ]; tot <- nrow(d)
    d <- d[d$conv == 0 & is.finite(d$se), ]; r <- rate(d$reject); cv <- rate(d$cover)
    V <- cure_n(c(k$p00, k$p00 + ifelse(k$delta == 0, 0.10, k$delta)), u_tau = k$u_tau, power = k$power, law = k$law)$V
    sd_asym <- sqrt(sum(V / c(0.5, 0.5)) / k$n)
    data.frame(k[, c("cell", "p00", "delta", "power", "u_tau", "law", "n")], reps = nrow(d), conv_rate = nrow(d) / tot,
               reject = r[1], mcse_reject = r[2], cover = cv[1], mcse_cover = cv[2],
               bias_diff = mean(d$diff) - k$delta, sd_diff = sd(d$diff), sd_asym = sd_asym, mean_se = mean(d$se)) }))
  write.csv(S, "summary_D.csv", row.names = FALSE); cat("D:", nrow(S), "cells\n")
}

## single-arm summaries (L, X)
single <- function(d, k) { tot <- nrow(d)
  ok0 <- d$conv0 %in% 0 & is.finite(d$se_pois); ok1 <- d$conv1 %in% 0 & is.finite(d$se_work)
  okL <- ok0 & ok1 & is.finite(d$LRT); a <- d[ok0, ]; b <- d[ok1, ]
  rj <- rate(d$LRT[okL] > qchisq(0.95, 1))
  cw <- rate(abs(a$p0_pois - k$p0) <= z * a$se_pois); cc <- rate(a$lo_pois <= k$p0 & k$p0 <= a$hi_pois)
  cc1 <- rate(b$lo_work <= k$p0 & k$p0 <= b$hi_work)
  data.frame(conv_pois = mean(ok0), conv_nb = mean(ok1), reps_LRT = sum(okL), mean_events = mean(d$events),
             bias_pois = mean(a$p0_pois) - k$p0, sd_pois = sd(a$p0_pois), mean_se_pois = mean(a$se_pois),
             cover_wald = cw[1], mcse_cover_wald = cw[2], cover_cloglog = cc[1], mcse_cover_cloglog = cc[2],
             bias_work = mean(b$p0_work) - k$p0, sd_work = sd(b$p0_work), cover_cloglog_work = cc1[1],
             reject_rho = rj[1], mcse_reject = rj[2], median_rho_hat = median(b$rho_hat))
}
L <- rd("L")
if (!is.null(L)) {
  S <- do.call(rbind, lapply(split(L, L$cell), function(d) { k <- d[1, ]
    cbind(k[, c("cell", "n", "p0", "target", "u_tau", "rho")],
          power_local = pnorm(k$rho * sqrt(k$n * law_test_power(1, 1, k$p0, 1)$I_eff) - z), single(d, k)) }))
  write.csv(S, "summary_L.csv", row.names = FALSE); cat("L:", nrow(S), "cells\n")
}
X <- rd("X")
if (!is.null(X)) {
  S <- do.call(rbind, lapply(split(X, X$cell), function(d) { k <- d[1, ]
    cbind(k[, c("cell", "scenario", "n", "p0", "u_tau", "true_lat", "fit_lat", "law", "cens")], single(d, k)) }))
  ref <- S[S$u_tau == 1, c("scenario", "n", "p0", "sd_pois")]; names(ref)[4] <- "sd_pois_full"
  S <- merge(S, ref, all.x = TRUE); S$IF_emp <- S$sd_pois / S$sd_pois_full
  S$IF_asym <- mapply(function(sc, p0, u, fl) if (sc %in% c("high_cure", "loglogistic", "binomial_count"))
    followup_inflation(p0, u, fl)$IF else NA, S$scenario, S$p0, S$u_tau, S$fit_lat)
  S <- S[order(S$cell), ]; write.csv(S, "summary_X.csv", row.names = FALSE); cat("X:", nrow(S), "cells\n")
}

## B: bootstrap vs asymptotic law test
B <- rd("B")
if (!is.null(B)) {
  S <- do.call(rbind, lapply(split(B, B$cell), function(d) { k <- d[1, ]; tot <- nrow(d)
    d <- d[is.finite(d$p_boot) & d$B_used >= 0.95 * 499, ]
    ra <- rate(d$p_asym < 0.05); rb <- rate(d$p_boot <= 0.05)
    data.frame(k[, c("cell", "n", "p0", "rho", "u_tau")], reps = nrow(d), usable = nrow(d) / tot,
               mean_B = mean(d$B_used), reject_asym = ra[1], mcse_asym = ra[2], reject_boot = rb[1], mcse_boot = rb[2]) }))
  write.csv(S, "summary_B.csv", row.names = FALSE); cat("B:", nrow(S), "cells\n")
}
