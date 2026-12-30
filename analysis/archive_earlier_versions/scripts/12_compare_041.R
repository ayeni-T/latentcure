#!/usr/bin/env Rscript
## Compare latentcure 0.4.0 and 0.4.1 (log-scale computation of theta0 * G) on
##  (a) all 24 real-data fits (3 data sets x 4 latencies x 2 laws) and their law tests;
##  (b) simulated replicates from the small-sample cells of studies S1, B/T and N, on identical data.
## Usage: Rscript scripts/12_compare_041.R <lib_0.4.0> <lib_0.4.1> [reps]
args <- commandArgs(trailingOnly = TRUE); L0 <- args[1]; L1 <- args[2]; R <- if (length(args) > 2) as.integer(args[3]) else 200
suppressMessages(library(survival))
data(nwtco, package = "survival"); data(bmt, package = "KMsurv")
nw <- data.frame(time = nwtco$edrel / 365.25, status = nwtco$rel, unfav = as.integer(nwtco$histol == 2), stage = factor(nwtco$stage, levels = 1:4))
bm <- data.frame(time = bmt$t2 / 365.25, status = bmt$d3, grp = factor(bmt$group, levels = 1:3, labels = c("ALL", "AML-low", "AML-high")))
e <- read.csv("data/e1684.csv"); e <- e[complete.cases(e[, c("FAILTIME", "FAILCENS", "TRT")]), ]
e <- data.frame(time = e$FAILTIME, status = e$FAILCENS, trt = e$TRT)
spec <- list(Wilms = list(f = Surv(time, status) ~ unfav + stage, l = ~ unfav + stage, d = nw),
             BMT = list(f = Surv(time, status) ~ grp, l = ~ grp, d = bm),
             E1684 = list(f = Surv(time, status) ~ trt, l = ~ trt, d = e))
run_real <- function(lib) {
  ns <- loadNamespace("latentcure", lib.loc = lib); on.exit(unloadNamespace("latentcure"))
  do.call(rbind, lapply(names(spec), function(nm) do.call(rbind, lapply(c("weibull", "lognormal", "loglogistic", "gengamma"), function(dd) {
    s <- spec[[nm]]; set.seed(1)
    lt <- ns$law_test(s$f, s$l, s$d, dd, starts = 8, quiet = TRUE)
    data.frame(data = nm, latency = dd, ll_pois = lt$poisson$loglik, ll_nb = lt$nb$loglik, LRT = lt$LRT, rho = lt$rho,
               p0_first = ns$cure_fraction(lt$poisson)$p0[1])
  })))) }
cat("version", as.character(packageVersion("latentcure", lib.loc = L0)), "vs", as.character(packageVersion("latentcure", lib.loc = L1)), "\n")
A <- run_real(L0); B <- run_real(L1)
cmp <- data.frame(A[, 1:2], d_ll_pois = B$ll_pois - A$ll_pois, d_ll_nb = B$ll_nb - A$ll_nb, LRT_040 = A$LRT, LRT_041 = B$LRT,
                  d_p0 = B$p0_first - A$p0_first)
print(cmp, digits = 4); write.csv(cmp, "compare_041_real.csv", row.names = FALSE)

## simulated replicates on identical data
cells <- expand.grid(n = c(50, 100), p0 = c(0.2, 0.5), u_tau = c(0.8, 1))
sim_one <- function(lib, k, r) {
  ns <- loadNamespace("latentcure", lib.loc = lib); on.exit(unloadNamespace("latentcure"))
  set.seed(7000 + 100 * k + r); d <- ns$rcure(cells$n[k], cells$p0[k], 0, "weibull", 0, 1 / 1.5, cells$u_tau[k])
  lt <- try(ns$law_test(Surv(time, status) ~ 1, data = d, starts = 3, quiet = TRUE), silent = TRUE)
  if (inherits(lt, "try-error")) return(c(NA, NA, NA))
  c(lt$LRT, lt$nb$par[1], ns$cure_fraction(lt$nb)$p0)
}
S <- do.call(rbind, lapply(seq_len(nrow(cells)), function(k) {
  a <- t(sapply(seq_len(R), function(r) sim_one(L0, k, r))); b <- t(sapply(seq_len(R), function(r) sim_one(L1, k, r)))
  ok <- complete.cases(a, b); crit <- qchisq(0.95, 1)
  data.frame(cells[k, ], reps = sum(ok), max_abs_dLRT = max(abs(a[ok, 1] - b[ok, 1])),
             decisions_differ = mean((a[ok, 1] > crit) != (b[ok, 1] > crit)),
             reject_040 = mean(a[ok, 1] > crit), reject_041 = mean(b[ok, 1] > crit),
             max_abs_dp0_nb = max(abs(a[ok, 3] - b[ok, 3])))
}))
print(S, digits = 3); write.csv(S, "compare_041_sim.csv", row.names = FALSE)
