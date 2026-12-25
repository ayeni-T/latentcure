#!/usr/bin/env Rscript
## Theory tables for the revision (latentcure >= 0.3.0): largest efficient fraction R_rho over a grid,
## cure-fraction variance with the Poisson law fixed (V_P) and with dispersion estimated (V_D), and the
## design table of required sample sizes.  Output: tables2/theory_*.csv
suppressMessages(library(latentcure)); dir.create("tables2", showWarnings = FALSE)
## 1. efficient fraction of rho over p0 in (0.02, 0.98), u_tau in [0.5, 1]
G <- expand.grid(p0 = seq(0.02, 0.98, by = 0.02), u_tau = c(seq(0.5, 0.99, by = 0.01), 0.995, 0.999, 1),
                 dist = c("weibull", "lognormal", "loglogistic"), stringsAsFactors = FALSE)
G$R <- mapply(function(p, u, d) tryCatch(cure_information(p, u, d, "nb")$R, error = function(e) NA), G$p0, G$u_tau, G$dist)
write.csv(G, "tables2/theory_R_grid.csv", row.names = FALSE)
print(do.call(rbind, lapply(split(G, G$dist), function(d) d[which.max(d$R), ])))
## 2. V_P and V_D (per patient), Weibull latency
V <- expand.grid(p0 = c(0.2, 0.4, 0.6, 0.8), u_tau = c(0.8, 0.9, 0.95, 1))
V$sd_P <- mapply(function(p, u) followup_inflation(p, u, "weibull", "poisson")$sd_per_patient, V$p0, V$u_tau)
V$sd_D <- mapply(function(p, u) followup_inflation(p, u, "weibull", "nb")$sd_per_patient, V$p0, V$u_tau)
V$IF_P <- V$sd_P / ave(V$sd_P * (V$u_tau == 1), V$p0, FUN = max)
V$IF_D <- V$sd_D / ave(V$sd_D * (V$u_tau == 1), V$p0, FUN = max)
write.csv(V, "tables2/theory_variance.csv", row.names = FALSE)
## 3. design table: total n for a difference Delta, Weibull latency, 1:1, two-sided 5%
D <- expand.grid(p00 = c(0.2, 0.4, 0.6), delta = c(0.05, 0.10, 0.15), u_tau = c(0.8, 0.9, 0.95, 1),
                 power = c(0.8, 0.9), law = c("poisson", "nb"), stringsAsFactors = FALSE)
D$n <- mapply(function(a, d, u, pw, l) cure_n(c(a, a + d), u_tau = u, power = pw, law = l)$n, D$p00, D$delta, D$u_tau, D$power, D$law)
write.csv(D, "tables2/theory_design.csv", row.names = FALSE)
cat("theory v2 done\n")
