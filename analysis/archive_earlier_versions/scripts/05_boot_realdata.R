#!/usr/bin/env Rscript
## Parametric-bootstrap law test (B = 1999, reverse Kaplan-Meier censoring) for the clinical data sets.
## Run after 04_real_data.R.  Usage: Rscript scripts/05_boot_realdata.R <TASK>   (TASK = 1..8; list printed by "Rscript scripts/05_boot_realdata.R list")
## Tasks: Wilms and BMT under their two AIC-best latencies; E1684 under all four latencies.
suppressMessages({ library(latentcure); library(survival) })
args <- commandArgs(trailingOnly = TRUE); B <- if (length(args) >= 2) as.integer(args[2]) else 1999
data(nwtco, package = "survival"); data(bmt, package = "KMsurv")
nw <- data.frame(time = nwtco$edrel / 365.25, status = nwtco$rel,
                 unfav = as.integer(nwtco$histol == 2), stage = factor(nwtco$stage, levels = 1:4))
bm <- data.frame(time = bmt$t2 / 365.25, status = bmt$d3,
                 grp = factor(bmt$group, levels = 1:3, labels = c("ALL", "AML-low", "AML-high")))
e <- read.csv("data/e1684.csv"); e <- e[complete.cases(e[, c("FAILTIME", "FAILCENS", "TRT")]), ]
e <- data.frame(time = e$FAILTIME, status = e$FAILCENS, trt = e$TRT)
spec <- list(Wilms = list(f = Surv(time, status) ~ unfav + stage, l = ~ unfav + stage, d = nw),
             BMT   = list(f = Surv(time, status) ~ grp, l = ~ grp, d = bm),
             E1684 = list(f = Surv(time, status) ~ trt, l = ~ trt, d = e))
top2 <- readRDS("tables2/top2.rds")
jobs <- rbind(data.frame(dataset = "Wilms", latency = top2$Wilms), data.frame(dataset = "BMT", latency = top2$BMT),
              data.frame(dataset = "E1684", latency = c("weibull", "lognormal", "loglogistic", "gengamma")))
if (args[1] == "list") { print(jobs); quit(save = "no") }
k <- jobs[as.integer(args[1]), ]; s <- spec[[k$dataset]]
set.seed(20261222 + as.integer(args[1]))
tt <- system.time(b <- law_test_bootstrap(s$f, s$l, s$d, k$latency, B = B, cens = "km", starts = 1))
dir.create("tables2/boot", showWarnings = FALSE)
write.csv(data.frame(k, LRT = b$LRT, p_asym = b$p.asymptotic, p_boot = b$p.bootstrap, B_used = b$B, seconds = tt[3]),
          sprintf("tables2/boot/boot_%d.csv", as.integer(args[1])), row.names = FALSE)
saveRDS(b$stat, sprintf("tables2/boot/stat_%d.rds", as.integer(args[1])))
