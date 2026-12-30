#!/usr/bin/env Rscript
## Truth for study I of sim7.R: the Poisson models fitted to Wilms (lognormal) and BMT (Weibull), as rep_I fits them
## (fit_cure(..., "poisson", starts = 8)); one row per covariate pattern in rep_I's order.  Usage: Rscript truth_I.R <out.csv>
suppressMessages({ library(latentcure); library(survival) })
data(nwtco, package = "survival"); data(bmt, package = "KMsurv")
nw <- data.frame(time = nwtco$edrel / 365.25, status = nwtco$rel, unfav = as.integer(nwtco$histol == 2),
                 stage = factor(nwtco$stage, levels = 1:4))
bm <- data.frame(time = bmt$t2 / 365.25, status = bmt$d3, grp = factor(bmt$group, levels = 1:3, labels = c("ALL", "AML-low", "AML-high")))
S <- list(Wilms = list(d = nw, f = Surv(time, status) ~ unfav + stage, l = ~ unfav + stage, dist = "lognormal"),
          BMT = list(d = bm, f = Surv(time, status) ~ grp, l = ~ grp, dist = "weibull"))
out <- do.call(rbind, lapply(names(S), function(nm) { s <- S[[nm]]
  set.seed(20261229 + 100000 * 7 + 10000 * match(nm, names(S)) + 1)          # seed of rep 1, where rep_I first fits FIT0
  f0 <- fit_cure(s$f, s$l, s$d, s$dist, "poisson", starts = 8)
  key <- apply(cbind(f0$Xc, f0$Xl), 1, paste, collapse = ","); pats <- unique(key); cf <- cure_fraction(f0)
  kf <- key[!duplicated(key)]; m <- match(pats, kf)
  data.frame(dataset = nm, pattern = seq_along(pats), label = pats, n = as.integer(table(factor(key, levels = pats))),
             p0 = cf$p0[m], loglik = f0$loglik) }))
write.csv(out, commandArgs(TRUE)[1], row.names = FALSE); print(out)
