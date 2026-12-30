#!/usr/bin/env Rscript
## Round 6: paired comparison of the 0.4.2 re-run with the stored results of the original runs.
## Because sim6.R reproduces the original seeds, replicate r of a cell uses the same simulated data set in both
## runs; equal event counts confirm this.  Old results are read from (relative to ~/CURE_project/round6):
##   ../results/cell_XXX.csv        S1-S3 (0.3.0)        ../results2/<D|L|B|X>_XXXX.csv  (0.3.0)
##   ../round3/results3/<N|T|Z>_XXXX.csv                 (0.4.0)
## Output: compare6_summary.csv (one row per study and cell).  Usage: Rscript compare6.R
rd <- function(files) if (length(files)) do.call(rbind, lapply(files, read.csv)) else NULL
crit <- qchisq(0.95, 1)
pair <- function(study, old, new, keys, dec) {
  if (is.null(old) || is.null(new)) return(NULL)
  m <- merge(old, new, by = keys, suffixes = c("_old", "_new"))
  if (!nrow(m)) return(NULL)
  do.call(rbind, lapply(split(m, m[[keys[1]]]), function(d) {
    ev <- if ("events_old" %in% names(d)) mean(d$events_old == d$events_new, na.rm = TRUE) else NA
    dd <- dec(d)
    data.frame(study = study, cell = d[[keys[1]]][1], paired = nrow(d), same_data = ev,
               decision_old = mean(dd$old, na.rm = TRUE), decision_new = mean(dd$new, na.rm = TRUE),
               decisions_differ = mean(dd$old != dd$new, na.rm = TRUE),
               max_abs_dp0 = if ("p0_pois_old" %in% names(d)) max(abs(d$p0_pois_old - d$p0_pois_new), na.rm = TRUE) else NA)
  }))
}
lrt_dec <- function(d) list(old = d$LRT_old > crit, new = d$LRT_new > crit)
out <- list()
## S1-S3: old cell_<id>.csv, id = cell_old; replicate order identical
oS <- rd(Sys.glob("../results/cell_*.csv")); nS <- rd(Sys.glob("results6/S_*.csv"))
if (!is.null(oS) && !is.null(nS)) { oS$cell_old <- oS$cell; nS$cell_old <- nS$cell_old
  out$S <- pair("S", oS[, c("cell_old", "rep", "events", "p0_pois", "LRT")], nS[, c("cell_old", "rep", "events", "p0_pois", "LRT")],
                c("cell_old", "rep"), lrt_dec) }
for (s in c("L", "X")) out[[s]] <- pair(s, rd(Sys.glob(sprintf("../results2/%s_*.csv", s))), rd(Sys.glob(sprintf("results6/%s_*.csv", s))),
                                         c("cell", "rep"), lrt_dec)
out$D <- pair("D", rd(Sys.glob("../results2/D_*.csv")), rd(Sys.glob("results6/D_*.csv")), c("cell", "rep"),
              function(d) list(old = d$reject_old == 1, new = d$reject_new == 1))
out$B <- pair("B", rd(Sys.glob("../results2/B_*.csv")), rd(Sys.glob("results6/B_*.csv")), c("cell", "rep"),
              function(d) list(old = d$p_boot_old < 0.05, new = d$p_boot_new < 0.05))
out$T <- pair("T", rd(Sys.glob("../round3/results3/T_*.csv")), rd(Sys.glob("results6/T_*.csv")), c("cell", "rep"),
              function(d) list(old = d$p_boot_old < 0.05, new = d$p_boot_new < 0.05))
out$Z <- pair("Z", rd(Sys.glob("../round3/results3/Z_*.csv")), rd(Sys.glob("results6/Z_*.csv")), c("cell", "rep"), lrt_dec)
out$N <- pair("N", rd(Sys.glob("../round3/results3/N_*.csv")), rd(Sys.glob("results6/N_*.csv")), c("cell", "rep"),
              function(d) list(old = d$LRT_C_old > crit, new = d$LRT_C_new > crit))
res <- do.call(rbind, out)
write.csv(res, "compare6_summary.csv", row.names = FALSE)
print(aggregate(cbind(paired, same_data, decisions_differ) ~ study, res,
                function(v) c(min = min(v), max = max(v)))[, 1:4], digits = 3)
cat("compare6 done:", nrow(res), "cells\n")
