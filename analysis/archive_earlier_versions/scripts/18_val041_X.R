#!/usr/bin/env Rscript
## Study X under latentcure 0.4.1 (follow-up to the round-5 validation).
## The round-5 check showed that 0.4.0 (and 0.3.0, whose likelihood code is identical) could return spurious
## log-likelihoods for generalized-gamma fits. Study X was run with 0.3.0, so this script re-runs, with the
## same per-replicate seeds:  all 12 "gengamma_fit" cells in full (5000 replicates), and the first chunk
## (1250 replicates) of every other study X cell, as a paired check against results2/.
## Usage:  Rscript scripts/18_val041_X.R setup | test | run <ARRAY_ID>       (run with R_LIBS pointing to the 0.4.1 library)
src <- "scripts/06_simulation_DLBX.R"
ex <- parse(src); for (e in ex[-length(ex)]) eval(e, globalenv())
stopifnot(as.character(packageVersion("latentcure")) == "0.4.1")
sel_tasks <- function() {
  des <- design()$X; tk <- tasks(des); tk$task <- seq_len(nrow(tk))
  gg <- des$cell[des$scenario == "gengamma_fit"]
  tk[tk$cell %in% gg | tk$chunk == 1, ]
}
a <- commandArgs(trailingOnly = TRUE)
if (length(a) == 0 || a[1] == "setup") {
  vt <- sel_tasks(); write.csv(vt, "valX_tasks.csv", row.names = FALSE)
  des <- design()$X; print(table(des$scenario[match(vt$cell, des$cell)]))
  cat(sprintf("-> sbatch --array=1-%d scripts/run_val041_X.slurm\n", nrow(vt)))
} else if (a[1] == "test") {
  cat("latentcure", as.character(packageVersion("latentcure")), "\n"); vt <- sel_tasks()
  for (i in c(1, nrow(vt))) { tt <- system.time(o <- run_task("X", vt$task[i], reps_override = 2))
    cat(sprintf("task %d (cell %d): %.1f s for 2 reps\n", vt$task[i], vt$cell[i], tt[3])) }
} else if (a[1] == "run") {
  vt <- read.csv("valX_tasks.csv"); r <- vt[as.integer(a[2]), ]; dir.create("results2_041", showWarnings = FALSE)
  o <- run_task("X", r$task)
  write.csv(o, sprintf("results2_041/X_%04d.csv", r$task), row.names = FALSE)
  cat("done X", r$task, nrow(o), "reps, latentcure", as.character(packageVersion("latentcure")), "\n")
}
