#!/usr/bin/env Rscript
## Round 6: parametric-bootstrap law test (B = 1999, reverse Kaplan-Meier censoring) for the clinical data,
## same eight fits and seeds as boot_realdata.R.  Run after real6.R (needs tables6/top2.rds).
## Usage: Rscript boot6.R list | Rscript boot6.R <TASK 1..8> [B]
suppressMessages({ library(latentcure); library(survival) })
VERSION <- Sys.getenv("LC_VERSION", "0.4.2"); stopifnot(as.character(packageVersion("latentcure")) == VERSION)
args <- commandArgs(trailingOnly = TRUE); B <- if (length(args) >= 2) as.integer(args[2]) else 1999
data(nwtco, package = "survival"); data(bmt, package = "KMsurv")
nw <- data.frame(time = nwtco$edrel / 365.25, status = nwtco$rel,
                 unfav = as.integer(nwtco$histol == 2), stage = factor(nwtco$stage, levels = 1:4))
bm <- data.frame(time = bmt$t2 / 365.25, status = bmt$d3,
                 grp = factor(bmt$group, levels = 1:3, labels = c("ALL", "AML-low", "AML-high")))
e <- read.csv("e1684.csv"); e <- e[complete.cases(e[, c("FAILTIME", "FAILCENS", "TRT")]), ]
e <- data.frame(time = e$FAILTIME, status = e$FAILCENS, trt = e$TRT)
spec <- list(Wilms = list(f = Surv(time, status) ~ unfav + stage, l = ~ unfav + stage, d = nw),
             BMT   = list(f = Surv(time, status) ~ grp, l = ~ grp, d = bm),
             E1684 = list(f = Surv(time, status) ~ trt, l = ~ trt, d = e))
top2 <- readRDS("tables6/top2.rds")
jobs <- rbind(data.frame(dataset = "Wilms", latency = top2$Wilms), data.frame(dataset = "BMT", latency = top2$BMT),
              data.frame(dataset = "E1684", latency = c("weibull", "lognormal", "loglogistic", "gengamma")))
if (args[1] == "list") { print(jobs); quit(save = "no") }
k <- jobs[as.integer(args[1]), ]; s <- spec[[k$dataset]]
set.seed(20261222 + as.integer(args[1]))
tt <- system.time(b <- law_test_bootstrap(s$f, s$l, s$d, k$latency, B = B, cens = "km", starts = 1, diagnostics = TRUE))
dir.create("tables6/boot", showWarnings = FALSE)
ok <- is.finite(b$stat)
write.csv(data.frame(k, LRT = b$LRT, p_asym = b$p.asymptotic, p_boot = b$p.bootstrap, B_used = b$B, B_requested = B,
                     boot_at_bound = mean(b$diag$at_bound[ok], na.rm = TRUE), seconds = tt[3]),
          sprintf("tables6/boot/boot_%d.csv", as.integer(args[1])), row.names = FALSE)
saveRDS(list(stat = b$stat, diag = b$diag), sprintf("tables6/boot/stat_%d.rds", as.integer(args[1])))
cat("boot6 task", args[1], "done\n")
