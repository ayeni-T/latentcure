#!/usr/bin/env Rscript
## Study X: 0.3.0 results (results2) against the 0.4.1 re-run (results2_041) on the same replicates.
## Writes valX_paired.csv (per cell: changes in fits, LRT and decisions) and valX_summary_041.csv
## (study X summaries recomputed from the 0.4.1 replicates, same definitions as summarize2.R).
suppressPackageStartupMessages(library(latentcure))
vt <- read.csv("valX_tasks.csv"); z <- qnorm(0.975); crit <- qchisq(0.95, 1)
rd <- function(dir) do.call(rbind, lapply(sprintf("%s/X_%04d.csv", dir, vt$task), function(f) if (file.exists(f)) read.csv(f)))
new <- rd("results2_041"); old <- rd("results2")
keys <- c("cell", "rep"); m <- merge(old, new, by = keys, suffixes = c("_030", "_041"))
mx <- function(x) if (any(is.finite(x))) max(abs(x), na.rm = TRUE) else NA
P <- do.call(rbind, lapply(split(m, m$cell), function(d) data.frame(
  cell = d$cell[1], scenario = d$scenario_030[1], n = d$n_030[1], p0 = d$p0_030[1], u_tau = d$u_tau_030[1], reps = nrow(d),
  max_dp0_pois = mx(d$p0_pois_041 - d$p0_pois_030), max_dp0_work = mx(d$p0_work_041 - d$p0_work_030),
  max_dLRT = mx(d$LRT_041 - d$LRT_030),
  decisions_differ = mean(xor(d$LRT_030 > crit, d$LRT_041 > crit), na.rm = TRUE),
  conv_differ = mean(xor(d$conv0_030 %in% 0, d$conv0_041 %in% 0) | xor(d$conv1_030 %in% 0, d$conv1_041 %in% 0)))))
write.csv(P, "valX_paired.csv", row.names = FALSE); print(P, digits = 3)
rate <- function(x) { x <- x[is.finite(x)]; p <- mean(x); c(p, sqrt(p * (1 - p) / length(x))) }
single <- function(d, k) {
  ok0 <- d$conv0 %in% 0 & is.finite(d$se_pois); ok1 <- d$conv1 %in% 0 & is.finite(d$se_work)
  okL <- ok0 & ok1 & is.finite(d$LRT); a <- d[ok0, ]; b <- d[ok1, ]
  rj <- rate(d$LRT[okL] > crit)
  cw <- rate(abs(a$p0_pois - k$p0) <= z * a$se_pois); cc <- rate(a$lo_pois <= k$p0 & k$p0 <= a$hi_pois)
  cc1 <- rate(b$lo_work <= k$p0 & k$p0 <= b$hi_work)
  data.frame(conv_pois = mean(ok0), conv_nb = mean(ok1), reps = nrow(d), reps_LRT = sum(okL), mean_events = mean(d$events),
             bias_pois = mean(a$p0_pois) - k$p0, sd_pois = sd(a$p0_pois), cover_wald = cw[1], cover_cloglog = cc[1],
             bias_work = mean(b$p0_work) - k$p0, sd_work = sd(b$p0_work), cover_cloglog_work = cc1[1],
             reject_rho = rj[1], mcse_reject = rj[2], median_rho_hat = median(b$rho_hat))
}
summ <- function(X, tag) { S <- do.call(rbind, lapply(split(X, X$cell), function(d) { k <- d[1, ]
  cbind(version = tag, k[, c("cell", "scenario", "n", "p0", "u_tau")], single(d, k)) }))
  ref <- S[S$u_tau == 1, c("scenario", "n", "p0", "sd_pois")]; names(ref)[4] <- "sd_pois_full"
  S <- merge(S, ref, all.x = TRUE); S$IF_emp <- S$sd_pois / S$sd_pois_full; S[order(S$cell), ] }
gg <- unique(new$cell[new$scenario == "gengamma_fit"])
S <- rbind(summ(old[old$cell %in% gg, ], "0.3.0"), summ(new[new$cell %in% gg, ], "0.4.1"))
write.csv(S, "valX_summary_041.csv", row.names = FALSE)
print(S[order(S$cell, S$version), c("version", "cell", "n", "p0", "u_tau", "reps", "bias_pois", "cover_wald", "cover_cloglog",
        "reject_rho", "IF_emp", "bias_work", "conv_nb")], digits = 3)
cat("\nOther scenarios (first chunk): max |dLRT|", max(P$max_dLRT[P$scenario != "gengamma_fit"], na.rm = TRUE),
    " max decisions differ", max(P$decisions_differ[P$scenario != "gengamma_fit"], na.rm = TRUE),
    " max |dp0_pois|", max(P$max_dp0_pois[P$scenario != "gengamma_fit"], na.rm = TRUE), "\n")
