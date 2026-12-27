#!/usr/bin/env Rscript
## Generalized-gamma latency fitted to lognormal data (the study X scenario), under latentcure 0.4.0 and 0.4.1
## on identical simulated data sets: Poisson and dispersed fits (4 starts), likelihood-ratio statistic,
## dispersed-model cure fraction and boundary indicator.
## Usage: Rscript scripts/16_val041_gengamma.R <lib_0.4.0> <lib_0.4.1> <CELL> [reps]    (CELL = 1..6)  -> val_gg/cell_<CELL>.csv
a <- commandArgs(trailingOnly = TRUE); L0 <- a[1]; L1 <- a[2]; cell <- as.integer(a[3])
R <- if (length(a) > 3) as.integer(a[4]) else 200
cells <- expand.grid(n = c(50, 200, 1000), p0 = c(0.2, 0.5), u_tau = 0.9); k <- cells[cell, ]
F1 <- survival::Surv(time, status) ~ 1
one <- function(ns, r) {
  set.seed(9100000 + 10000 * cell + r)
  d <- ns$rcure(k$n, k$p0, 0, "lognormal", 0, 1 / 1.5, k$u_tau)
  lt <- try(ns$law_test(F1, data = d, dist = "gengamma", starts = 4, quiet = TRUE), silent = TRUE)
  if (inherits(lt, "try-error")) return(rep(NA, 6))
  c(lt$poisson$loglik, lt$nb$loglik, lt$LRT, ns$cure_fraction(lt$poisson)$p0, ns$cure_fraction(lt$nb)$p0,
    as.numeric(isTRUE(lt$rho_at_bound)))
}
run <- function(lib) {
  ns <- loadNamespace("latentcure", lib.loc = lib); on.exit(unloadNamespace("latentcure"))
  cat("latentcure", as.character(packageVersion("latentcure", lib.loc = lib)), "\n")
  t(sapply(seq_len(R), function(r) one(ns, r)))
}
A <- run(L0); B <- run(L1)
nm <- c("ll0", "ll1", "LRT", "p0_pois", "p0_nb", "atb")
out <- data.frame(cell = cell, k, rep = seq_len(R), setNames(as.data.frame(A), paste0(nm, "_040")),
                  setNames(as.data.frame(B), paste0(nm, "_041")))
dir.create("val_gg", showWarnings = FALSE); write.csv(out, sprintf("val_gg/cell_%d.csv", cell), row.names = FALSE)
cat("done cell", cell, R, "reps\n")
