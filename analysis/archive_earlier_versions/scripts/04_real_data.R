#!/usr/bin/env Rscript
## Real-data analysis, revision (latentcure >= 0.3.0): Wilms tumor (nwtco), bone marrow transplant (bmt), E1684.
## Input: data/e1684.csv.  Output: tables2/*.csv, figdata2/*.csv.
suppressMessages({ library(latentcure); library(survival) })
stopifnot(packageVersion("latentcure") >= "0.3.0")
dir.create("tables2", showWarnings = FALSE); dir.create("figdata2", showWarnings = FALSE)
set.seed(20261222)

## ---------------- data ----------------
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

## ---------------- 1. law test under every latency ----------------
LT <- list()
T1 <- do.call(rbind, lapply(names(spec), function(nm) do.call(rbind, lapply(dists, function(dd) { s <- spec[[nm]]
  lt <- law_test(s$f, s$l, s$d, dd, starts = 8, quiet = TRUE); LT[[nm]][[dd]] <<- lt
  data.frame(dataset = nm, latency = dd, n = lt$poisson$n, events = lt$poisson$events,
             logLik_pois = lt$poisson$loglik, logLik_nb = lt$nb$loglik,
             AIC_pois = -2 * lt$poisson$loglik + 2 * length(lt$poisson$par), LRT = lt$LRT, p = lt$p.value,
             rho = lt$rho, eff_fraction = lt$efficient_fraction, se_inflation = lt$se_inflation,
             Q = if (is.null(lt$poisson$Q)) NA else lt$poisson$Q, rho_at_bound = lt$nb$rho_at_bound) }))))
T1$dAIC <- ave(T1$AIC_pois, T1$dataset, FUN = function(a) a - min(a))
write.csv(T1, "tables2/law_tests.csv", row.names = FALSE); print(T1, digits = 3)
top2 <- lapply(split(T1, T1$dataset), function(d) d$latency[order(d$AIC_pois)][1:2])

## ---------------- 2. cure fractions with bounded intervals (Table 3) ----------------
lab <- function(cf) apply(cf[, seq_len(ncol(cf) - 4), drop = FALSE], 1, paste, collapse = ",")
T3 <- do.call(rbind, lapply(names(spec), function(nm) do.call(rbind, lapply(top2[[nm]], function(dd) {
  f0 <- LT[[nm]][[dd]]$poisson; f1 <- LT[[nm]][[dd]]$nb; a <- cure_fraction(f0); b <- cure_fraction(f1)
  fc <- followup_check(f0)
  data.frame(dataset = nm, latency = dd, rank = match(dd, top2[[nm]]), pattern = lab(a), n = fc$n, events = fc$events,
             p0_pois = a$p0, lo_pois = a$lower, hi_pois = a$upper, p0_nb = b$p0, lo_nb = b$lower, hi_nb = b$upper,
             u_tau = fc$u_tau, IF = fc$IF) }))))
write.csv(T3, "tables2/cure_fractions.csv", row.names = FALSE)

## ---------------- 3. contrasts ----------------
ctr <- function(nm, dd, law, nd, label) { f <- LT[[nm]][[dd]][[if (law == "poisson") "poisson" else "nb"]]
  cc <- cure_contrast(f, nd); k <- cc$contrast
  data.frame(dataset = nm, latency = dd, law = law, contrast = label,
             p0_ref = cc$cure$p0[1], lo_ref = cc$cure$lower[1], hi_ref = cc$cure$upper[1],
             p0_cmp = cc$cure$p0[2], lo_cmp = cc$cure$lower[2], hi_cmp = cc$cure$upper[2],
             diff = k$estimate[1], diff_se = k$se[1], diff_lo = k$lower[1], diff_hi = k$upper[1], diff_p = k$p.value[1],
             ratio = k$estimate[2], ratio_lo = k$lower[2], ratio_hi = k$upper[2]) }
TC <- rbind(
  do.call(rbind, lapply(1:4, function(s) ctr("Wilms", top2$Wilms[1], "poisson",
          data.frame(unfav = c(0, 1), stage = factor(c(s, s), levels = 1:4)), paste0("unfavorable vs favorable, stage ", s)))),
  ctr("BMT", top2$BMT[1], "poisson", data.frame(grp = factor(c("ALL", "AML-low"), levels(bm$grp))), "AML low risk vs ALL"),
  ctr("BMT", top2$BMT[1], "poisson", data.frame(grp = factor(c("AML-high", "AML-low"), levels(bm$grp))), "AML low vs AML high risk"),
  do.call(rbind, lapply(dists, function(dd) rbind(ctr("E1684", dd, "poisson", data.frame(trt = 0:1), "interferon vs observation"),
                                                   ctr("E1684", dd, "nb", data.frame(trt = 0:1), "interferon vs observation")))))
write.csv(TC, "tables2/cure_contrasts.csv", row.names = FALSE)

## E1684 within-follow-up contrasts (Table 4): survival at 2, 5, 9 years and RMST to 9 years
taus <- tapply(e$time, e$trt, max)
T4 <- do.call(rbind, lapply(dists, function(dd) do.call(rbind, lapply(c("poisson", "nb"), function(law) {
  f <- LT$E1684[[dd]][[if (law == "poisson") "poisson" else "nb"]]
  sc <- survival_contrast(f, data.frame(trt = 0:1), times = c(2, 5, 9), tau = 9)
  u <- followup_check(f); u <- u[order(u$trt), ]
  data.frame(latency = dd, law = law, sc, u_obs = u$u_tau[1], u_ifn = u$u_tau[2]) }))))
write.csv(T4, "tables2/e1684_finite_time.csv", row.names = FALSE)
## nonparametric reference: Kaplan-Meier at 2, 5, 9 years and RMST to 9 years by arm
km <- survfit(Surv(time, status) ~ trt, e); sk <- summary(km, times = c(2, 5, 9))
write.csv(data.frame(trt = rep(0:1, each = 3), time = sk$time, surv = sk$surv, se = sk$std.err),
          "tables2/e1684_km.csv", row.names = FALSE)
rm9 <- summary(km, rmean = 9)$table; write.csv(rm9, "tables2/e1684_km_rmst.csv")

## ---------------- 4. follow-up needed and design in calendar time (E1684 observation arm) ----------------
TF <- lapply(c("lognormal", "gengamma"), function(dd) { f <- LT$E1684[[dd]]$poisson
  r <- followup_required(c = c(0.10, 0.25), fit = f, newdata = data.frame(trt = 0))
  X <- followup_check(f); X <- X[order(X$trt), ]
  b <- latentcure:::.blocks(ncol(f$Xc), ncol(f$Xl), TRUE, dd == "gengamma")
  mu0 <- f$par[b$lat][1]; s <- exp(f$par[b$lsig]); L <- latentcure:::.lat(dd, f$Q)
  des <- do.call(rbind, lapply(c(5, 10, 15), function(T) { u <- L$F((log(T) - mu0) / s)
    data.frame(years = T, u_tau = u, n_delta10 = cure_n(c(X$p0[1], X$p0[1] + 0.10), u_tau = u, dist = dd, Q = f$Q)$n) }))
  list(req = data.frame(latency = dd, r), design = data.frame(latency = dd, p0_ctrl = X$p0[1], des)) })
write.csv(do.call(rbind, lapply(TF, `[[`, "req")), "tables2/e1684_followup_required.csv", row.names = FALSE)
write.csv(do.call(rbind, lapply(TF, `[[`, "design")), "tables2/e1684_design_calendar.csv", row.names = FALSE)

## ---------------- 5. follow-up truncation study (best latency) ----------------
trunc <- function(nm, dd, taus, rows) { s <- spec[[nm]]; do.call(rbind, lapply(taus, function(tau) {
  d <- s$d; d$status <- d$status * (d$time <= tau); d$time <- pmin(d$time, tau)
  f0 <- fit_cure(s$f, s$l, d, dd, "poisson", starts = 6)
  a <- cure_fraction(f0)[rows, ]; fc <- followup_check(f0, tau = tau)[rows, ]
  data.frame(dataset = nm, latency = dd, tau = tau, pattern = lab(cure_fraction(f0))[rows], events = sum(d$status),
             p0_pois = a$p0, se_pois = a$se, u_tau = fc$u_tau, IF_pred = fc$IF) })) }
T5 <- rbind(trunc("Wilms", top2$Wilms[1], c(1, 2, 3, 5, max(nw$time)), c(5, 8)),
            trunc("BMT", top2$BMT[1], c(1, 1.5, 2, 3, max(bm$time)), 1:3))
T5$IF_obs <- ave(T5$se_pois, T5$dataset, T5$pattern, FUN = function(v) v / v[length(v)])
write.csv(T5, "tables2/truncation_study.csv", row.names = FALSE)

## ---------------- 6. curves for Figure 3 ----------------
kmd <- function(nm, dat, strata) { k <- survfit(as.formula(paste("Surv(time, status) ~", strata)), dat)
  s <- summary(k, censored = TRUE); data.frame(dataset = nm, group = sub(".*=", "", as.character(s$strata)), time = s$time, surv = s$surv) }
write.csv(rbind(kmd("Wilms", nw, "unfav"), kmd("BMT", bm, "grp"), kmd("E1684", e, "trt")), "figdata2/km.csv", row.names = FALSE)
avg <- function(f, dat, by, tt) { S <- pop_survival(f, tt, newdata = dat); S$grp <- rep(as.character(dat[[by]]), each = length(tt))
  aggregate(surv ~ grp + time, S, mean) }
cur <- rbind(
  data.frame(dataset = "Wilms", latency = top2$Wilms[1], avg(LT$Wilms[[top2$Wilms[1]]]$poisson, nw, "unfav", seq(0.02, 18, length.out = 250))),
  data.frame(dataset = "BMT", latency = top2$BMT[1], avg(LT$BMT[[top2$BMT[1]]]$poisson, bm, "grp", seq(0.02, 7.5, length.out = 250))),
  do.call(rbind, lapply(c("lognormal", "gengamma"), function(dd) { p <- pop_survival(LT$E1684[[dd]]$poisson, seq(0.02, 40, length.out = 400), data.frame(trt = 0:1))
    data.frame(dataset = "E1684", latency = dd, grp = as.character(p$trt), time = p$time, surv = p$surv) })))
write.csv(cur, "figdata2/curves.csv", row.names = FALSE)
writeLines(c(sprintf("E1684 max follow-up: %.2f years", max(e$time)), sprintf("top2 %s: %s", names(top2), sapply(top2, paste, collapse = ", "))),
           "tables2/notes.txt")
saveRDS(top2, "tables2/top2.rds")
cat("real data v2 done\n")
