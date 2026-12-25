#!/usr/bin/env Rscript
## Real-data checks for the third revision (latentcure >= 0.4.0).
##  1. Law test of every data set and latency refitted under the four bounds on log(1 + rho).
##  2. Efficient-score test for every data set and latency.
##  3. Profile-likelihood intervals for the E1684 difference in cure fractions (interferon minus observation),
##     under the four latencies and both laws, beside the Wald and cloglog-based intervals.
##  4. The same for BMT (AML low risk minus AML high risk).
## Input: data/e1684.csv.  Output: tables3/*.csv
suppressMessages({ library(latentcure); library(survival) })
stopifnot(packageVersion("latentcure") >= "0.4.0")
dir.create("tables3", showWarnings = FALSE)
set.seed(20261224)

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
dists <- c("weibull", "lognormal", "loglogistic", "gengamma")
BOUNDS <- list(A = c(-7, 8), B = c(-9, 10), C = c(-9, 12), D = c(-12, 15))

## 1. bounds sensitivity of the law test
T1 <- do.call(rbind, lapply(names(spec), function(nm) do.call(rbind, lapply(dists, function(dd) {
  s <- spec[[nm]]; f0 <- fit_cure(s$f, s$l, s$d, dd, "poisson", starts = 8)
  do.call(rbind, lapply(names(BOUNDS), function(b) {
    f1 <- try(fit_cure(s$f, s$l, s$d, dd, "nb", starts = 8, init = append(f0$par, 0.01, after = 0),
                       bounds = BOUNDS[[b]]), silent = TRUE)
    if (inherits(f1, "try-error")) return(data.frame(dataset = nm, latency = dd, bounds = b, logLik_nb = NA,
                                                     rho = NA, at_bound = NA, LRT = NA, p = NA))
    lrt <- max(2 * (f1$loglik - f0$loglik), 0)
    data.frame(dataset = nm, latency = dd, bounds = b, logLik_pois = f0$loglik, logLik_nb = f1$loglik,
               rho = f1$rho, at_bound = f1$rho_at_bound, LRT = lrt, p = pchisq(lrt, 1, lower.tail = FALSE))
  })) }))))
write.csv(T1, "tables3/law_tests_bounds.csv", row.names = FALSE); print(T1, digits = 4)

## 2. efficient-score test
T2 <- do.call(rbind, lapply(names(spec), function(nm) do.call(rbind, lapply(dists, function(dd) {
  s <- spec[[nm]]
  st <- withCallingHandlers(score_test(s$f, s$l, s$d, dd, starts = 8, quiet = TRUE),
                            warning = function(w) invokeRestart("muffleWarning"))
  data.frame(dataset = nm, latency = dd, score = st$stat, z = st$z, p = st$p.value, R = st$R, I_eff = st$I_eff) }))))
write.csv(T2, "tables3/score_tests.csv", row.names = FALSE); print(T2, digits = 4)

## 3-4. profile-likelihood intervals for cure-fraction differences
prof_one <- function(nm, nd, lab) do.call(rbind, lapply(dists, function(dd) do.call(rbind, lapply(c("poisson", "nb"), function(lw) {
  s <- spec[[nm]]
  f0 <- fit_cure(s$f, s$l, s$d, dd, "poisson", starts = 8)
  f <- if (lw == "poisson") f0 else fit_cure(s$f, s$l, s$d, dd, "nb", starts = 8, init = append(f0$par, 0.01, after = 0))
  cc <- cure_contrast(f, nd)$cure
  pc <- try(profile_contrast(f, nd), silent = TRUE)
  if (inherits(pc, "try-error")) return(data.frame(dataset = nm, contrast = lab, latency = dd, law = lw, error = as.character(pc)))
  write.csv(pc$profile, sprintf("tables3/profile_%s_%s_%s.csv", nm, dd, lw), row.names = FALSE)
  data.frame(dataset = nm, contrast = lab, latency = dd, law = lw, p0_ref = cc$p0[1], p0_cmp = cc$p0[2], pc$interval,
             error = NA)
}))))
P <- rbind(prof_one("E1684", data.frame(trt = c(0, 1)), "IFN - observation"),
           prof_one("BMT", data.frame(grp = factor(c("AML-high", "AML-low"), levels = levels(bm$grp))), "AML low - AML high"))
write.csv(P, "tables3/profile_contrasts.csv", row.names = FALSE); print(P, digits = 3)
cat("latentcure", as.character(packageVersion("latentcure")), "\n")
