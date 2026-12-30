#!/usr/bin/env Rscript
## Round 6: theory tables and every clinical analysis of the paper under one latentcure version.
## Merges theory_v2.R, real_data_v2.R, round3/real_data_v3.R and round4/real_data_v4_profile.R, with additions
## asked for in the co-author review:
##   * AIC of the Poisson and the dispersed model for every data set and latency (all eight E1684 models);
##   * both information evaluations for rho: R_dispersed (observed information at the dispersed estimate,
##     efficient_fraction) and R_poisson (observed information at the Poisson estimate, used by score_test);
##   * an automatic multistart check of every fit (MS random starts) with the spread of the maximized values;
##   * numbers at risk at 0, 2, 5 and 9 years (E1684) and 0, 2, 5, 10, 15 years (Wilms);
##   * in the truncation study, effective follow-up from both the truncated fit and the full-data fit.
## Input: e1684.csv.  Output: tables6/*.csv, figdata6/*.csv.  Usage: Rscript real6.R
suppressMessages({ library(latentcure); library(survival) })
VERSION <- Sys.getenv("LC_VERSION", "0.4.2"); stopifnot(as.character(packageVersion("latentcure")) == VERSION)
dir.create("tables6", showWarnings = FALSE); dir.create("figdata6", showWarnings = FALSE)
MS <- as.integer(Sys.getenv("LC_MULTISTART", "100"))

## ---------------- theory tables (theory_v2.R) ----------------
set.seed(20261222)
G <- expand.grid(p0 = seq(0.02, 0.98, by = 0.02), u_tau = c(seq(0.5, 0.99, by = 0.01), 0.995, 0.999, 1),
                 dist = c("weibull", "lognormal", "loglogistic"), stringsAsFactors = FALSE)
G$R <- mapply(function(p, u, d) tryCatch(cure_information(p, u, d, "nb")$R, error = function(e) NA), G$p0, G$u_tau, G$dist)
write.csv(G, "tables6/theory_R_grid.csv", row.names = FALSE)
V <- expand.grid(p0 = c(0.2, 0.4, 0.6, 0.8), u_tau = c(0.8, 0.9, 0.95, 1))
V$sd_P <- mapply(function(p, u) followup_inflation(p, u, "weibull", "poisson")$sd_coef, V$p0, V$u_tau)
V$sd_D <- mapply(function(p, u) followup_inflation(p, u, "weibull", "nb")$sd_coef, V$p0, V$u_tau)
V$IF_P <- V$sd_P / ave(V$sd_P * (V$u_tau == 1), V$p0, FUN = max)
V$IF_D <- V$sd_D / ave(V$sd_D * (V$u_tau == 1), V$p0, FUN = max)
write.csv(V, "tables6/theory_variance.csv", row.names = FALSE)
D <- expand.grid(p00 = c(0.2, 0.4, 0.6), delta = c(0.05, 0.10, 0.15), u_tau = c(0.8, 0.9, 0.95, 1),
                 power = c(0.8, 0.9), law = c("poisson", "nb"), stringsAsFactors = FALSE)
D$n <- mapply(function(a, d, u, pw, l) cure_n(c(a, a + d), u_tau = u, power = pw, law = l)$n, D$p00, D$delta, D$u_tau, D$power, D$law)
write.csv(D, "tables6/theory_design.csv", row.names = FALSE)
FI <- expand.grid(p0 = c(0.2, 0.4, 0.6, 0.8), u_tau = seq(0.5, 1, by = 0.01))        # Figure 1(a) curves
FI$IF_P <- mapply(function(p, u) followup_inflation(p, u, "weibull", "poisson")$IF, FI$p0, FI$u_tau)
FI$IF_D <- mapply(function(p, u) followup_inflation(p, u, "weibull", "nb")$IF, FI$p0, FI$u_tau)
write.csv(FI, "figdata6/fig1_inflation.csv", row.names = FALSE)

## ---------------- data ----------------
set.seed(20261222)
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
dists <- c("weibull", "lognormal", "loglogistic", "gengamma")
BOUNDS <- list(A = c(-7, 8), B = c(-9, 10), C = c(-9, 12), D = c(-12, 15))
aic <- function(f) -2 * f$loglik + 2 * length(f$par)
rbind_fill <- function(lst) { nm <- unique(unlist(lapply(lst, names)))
  do.call(rbind, lapply(lst, function(d) { for (k in setdiff(nm, names(d))) d[[k]] <- NA; d[, nm] })) }

## ---------------- 1. law tests, AIC of both laws, both information evaluations ----------------
LT <- list()
T1 <- do.call(rbind, lapply(names(spec), function(nm) do.call(rbind, lapply(dists, function(dd) { s <- spec[[nm]]
  lt <- law_test(s$f, s$l, s$d, dd, starts = 8, quiet = TRUE); LT[[nm]][[dd]] <<- lt
  sc <- tryCatch(latentcure:::.score_stat(lt$poisson), error = function(e) list(stat = NA, z = NA, R = NA, I_eff = NA))
  data.frame(dataset = nm, latency = dd, n = lt$poisson$n, events = lt$poisson$events,
             k_pois = length(lt$poisson$par), k_nb = length(lt$nb$par),
             logLik_pois = lt$poisson$loglik, logLik_nb = lt$nb$loglik,
             AIC_pois = aic(lt$poisson), AIC_nb = aic(lt$nb), LRT = lt$LRT, p = lt$p.value,
             rho = lt$rho, rho_at_bound = lt$nb$rho_at_bound,
             R_dispersed = lt$efficient_fraction, se_infl_dispersed = lt$se_inflation,
             score = sc$stat, z = sc$z, R_poisson = sc$R, Ieff_poisson = sc$I_eff,
             p_score = if (is.finite(sc$stat)) pchisq(sc$stat, 1, lower.tail = FALSE) else NA,
             Q_pois = if (is.null(lt$poisson$Q)) NA else lt$poisson$Q, Q_nb = if (is.null(lt$nb$Q)) NA else lt$nb$Q) }))))
T1$dAIC_pois <- ave(T1$AIC_pois, T1$dataset, FUN = function(a) a - min(a))
T1$dAIC_all <- ave(pmin(T1$AIC_pois, T1$AIC_nb), T1$dataset, FUN = function(a) a - min(a))   # helper only
mins <- tapply(c(T1$AIC_pois, T1$AIC_nb), rep(T1$dataset, 2), min)
T1$dAIC_pois_all <- T1$AIC_pois - mins[T1$dataset]; T1$dAIC_nb_all <- T1$AIC_nb - mins[T1$dataset]
write.csv(T1, "tables6/law_tests.csv", row.names = FALSE); print(T1, digits = 3)
top2 <- lapply(split(T1, T1$dataset), function(d) d$latency[order(d$AIC_pois)][1:2])
saveRDS(top2, "tables6/top2.rds")

## ---------------- 2. multistart check of every fit ----------------
MSR <- do.call(rbind, lapply(names(spec), function(nm) do.call(rbind, lapply(dists, function(dd) {
  s <- spec[[nm]]; do.call(rbind, lapply(c("poisson", "nb"), function(lw) {
    set.seed(20261228 + match(nm, names(spec)) * 100 + match(dd, dists) * 10 + (lw == "nb"))
    ref <- LT[[nm]][[dd]][[if (lw == "poisson") "poisson" else "nb"]]
    ll <- vapply(seq_len(MS), function(i) { f <- try(fit_cure(s$f, s$l, s$d, dd, lw, starts = 1), silent = TRUE)
      if (inherits(f, "try-error")) NA_real_ else f$loglik }, numeric(1))
    data.frame(dataset = nm, latency = dd, law = lw, starts = MS, reported = ref$loglik,
               best = max(ll, na.rm = TRUE), worst = min(ll, na.rm = TRUE), failed = sum(is.na(ll)),
               within_0.01_of_best = mean(abs(ll - max(ll, na.rm = TRUE)) < 0.01, na.rm = TRUE),
               reported_minus_best = ref$loglik - max(ll, na.rm = TRUE)) })) }))))
write.csv(MSR, "tables6/multistart.csv", row.names = FALSE); print(MSR, digits = 4)

## ---------------- 3. bounds sensitivity (real_data_v3.R) ----------------
TB <- do.call(rbind, lapply(names(spec), function(nm) do.call(rbind, lapply(dists, function(dd) {
  s <- spec[[nm]]; f0 <- LT[[nm]][[dd]]$poisson
  do.call(rbind, lapply(names(BOUNDS), function(b) {
    f1 <- try(fit_cure(s$f, s$l, s$d, dd, "nb", starts = 8, init = append(f0$par, 0.01, after = 0), bounds = BOUNDS[[b]]), silent = TRUE)
    if (inherits(f1, "try-error")) return(data.frame(dataset = nm, latency = dd, bounds = b, logLik_nb = NA, rho = NA, at_bound = NA, LRT = NA))
    data.frame(dataset = nm, latency = dd, bounds = b, logLik_nb = f1$loglik, rho = f1$rho, at_bound = f1$rho_at_bound,
               LRT = max(2 * (f1$loglik - f0$loglik), 0)) })) }))))
write.csv(TB, "tables6/law_tests_bounds.csv", row.names = FALSE)

## ---------------- 4. cure fractions (Table 7) ----------------
lab <- function(cf) apply(cf[, seq_len(ncol(cf) - 4), drop = FALSE], 1, paste, collapse = ",")
T3 <- do.call(rbind, lapply(names(spec), function(nm) do.call(rbind, lapply(dists, function(dd) {
  f0 <- LT[[nm]][[dd]]$poisson; f1 <- LT[[nm]][[dd]]$nb; a <- cure_fraction(f0); b <- cure_fraction(f1)
  fc <- followup_check(f0); fc1 <- followup_check(f1)
  data.frame(dataset = nm, latency = dd, rank = match(dd, top2[[nm]]), pattern = lab(a), n = fc$n, events = fc$events,
             p0_pois = a$p0, se_pois = a$se, lo_pois = a$lower, hi_pois = a$upper,
             p0_nb = b$p0, se_nb = b$se, lo_nb = b$lower, hi_nb = b$upper,
             u_tau = fc$u_tau, IF = fc$IF, u_tau_nb = fc1$u_tau) }))))
write.csv(T3, "tables6/cure_fractions.csv", row.names = FALSE)

## ---------------- 5. contrasts, profile intervals, finite-time (Table 8) ----------------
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
  do.call(rbind, lapply(dists, function(dd) rbind(
    ctr("BMT", dd, "poisson", data.frame(grp = factor(c("ALL", "AML-low"), levels(bm$grp))), "AML low risk vs ALL"),
    ctr("BMT", dd, "poisson", data.frame(grp = factor(c("AML-high", "AML-low"), levels(bm$grp))), "AML low vs AML high risk")))),
  do.call(rbind, lapply(dists, function(dd) rbind(ctr("E1684", dd, "poisson", data.frame(trt = 0:1), "interferon vs observation"),
                                                   ctr("E1684", dd, "nb", data.frame(trt = 0:1), "interferon vs observation")))))
write.csv(TC, "tables6/cure_contrasts.csv", row.names = FALSE)
prof_one <- function(nm, nd, lab) rbind_fill(lapply(dists, function(dd) rbind_fill(lapply(c("poisson", "nb"), function(lw) {
  f <- LT[[nm]][[dd]][[if (lw == "poisson") "poisson" else "nb"]]
  pc <- try(profile_contrast(f, nd), silent = TRUE)
  if (inherits(pc, "try-error")) return(data.frame(dataset = nm, contrast = lab, latency = dd, law = lw, error = as.character(pc)))
  write.csv(pc$profile, sprintf("tables6/profile_%s_%s_%s.csv", nm, dd, lw), row.names = FALSE)
  data.frame(dataset = nm, contrast = lab, latency = dd, law = lw, pc$interval, error = NA) }))))
P <- rbind_fill(list(prof_one("E1684", data.frame(trt = c(0, 1)), "IFN - observation"),
           prof_one("BMT", data.frame(grp = factor(c("AML-high", "AML-low"), levels = levels(bm$grp))), "AML low - AML high")))
write.csv(P, "tables6/profile_contrasts.csv", row.names = FALSE)
T4 <- do.call(rbind, lapply(dists, function(dd) do.call(rbind, lapply(c("poisson", "nb"), function(law) {
  f <- LT$E1684[[dd]][[if (law == "poisson") "poisson" else "nb"]]
  sc <- survival_contrast(f, data.frame(trt = 0:1), times = c(2, 5, 9), tau = 9)
  u <- followup_check(f); u <- u[order(u$trt), ]
  data.frame(latency = dd, law = law, sc, u_obs = u$u_tau[1], u_ifn = u$u_tau[2]) }))))
write.csv(T4, "tables6/e1684_finite_time.csv", row.names = FALSE)
km <- survfit(Surv(time, status) ~ trt, e); sk <- summary(km, times = c(2, 5, 9))
write.csv(data.frame(trt = rep(0:1, each = 3), time = sk$time, surv = sk$surv, se = sk$std.err, lower = sk$lower,
                     upper = sk$upper, n_risk = sk$n.risk), "tables6/e1684_km.csv", row.names = FALSE)
write.csv(summary(km, rmean = 9)$table, "tables6/e1684_km_rmst.csv")
risk <- function(nm, dat, by, tt) { k <- survfit(as.formula(paste("Surv(time, status) ~", by)), dat)
  s <- summary(k, times = tt, extend = TRUE); data.frame(dataset = nm, group = sub(".*=", "", as.character(s$strata)),
  time = s$time, n_risk = s$n.risk, surv = s$surv) }
write.csv(rbind(risk("E1684", e, "trt", c(0, 2, 5, 9)), risk("Wilms", nw, "unfav", c(0, 2, 5, 10, 15)),
                risk("BMT", bm, "grp", c(0, 1, 2, 5))), "tables6/numbers_at_risk.csv", row.names = FALSE)

## ---------------- 6. follow-up required and calendar design (E1684 observation arm) ----------------
TF <- lapply(c("lognormal", "gengamma"), function(dd) { f <- LT$E1684[[dd]]$poisson
  r <- followup_required(c = c(0.10, 0.25), fit = f, newdata = data.frame(trt = 0))
  X <- followup_check(f); X <- X[order(X$trt), ]
  b <- latentcure:::.blocks(ncol(f$Xc), ncol(f$Xl), TRUE, dd == "gengamma")
  mu0 <- f$par[b$lat][1]; s <- exp(f$par[b$lsig]); L <- latentcure:::.lat(dd, f$Q)
  des <- do.call(rbind, lapply(c(5, 10, 15), function(T) { u <- L$F((log(T) - mu0) / s)
    data.frame(years = T, u_tau = u, n_delta10 = cure_n(c(X$p0[1], X$p0[1] + 0.10), u_tau = u, dist = dd, Q = f$Q)$n) }))
  list(req = data.frame(latency = dd, r), design = data.frame(latency = dd, p0_ctrl = X$p0[1], des)) })
write.csv(do.call(rbind, lapply(TF, `[[`, "req")), "tables6/e1684_followup_required.csv", row.names = FALSE)
write.csv(do.call(rbind, lapply(TF, `[[`, "design")), "tables6/e1684_design_calendar.csv", row.names = FALSE)

## ---------------- 7. follow-up truncation study ----------------
trunc <- function(nm, dd, taus, rows) { s <- spec[[nm]]; ffull <- LT[[nm]][[dd]]$poisson
  do.call(rbind, lapply(taus, function(tau) {
    d <- s$d; d$status <- d$status * (d$time <= tau); d$time <- pmin(d$time, tau)
    f0 <- fit_cure(s$f, s$l, d, dd, "poisson", starts = 6)
    a <- cure_fraction(f0)[rows, ]; fc <- followup_check(f0, tau = tau)[rows, ]
    fcf <- followup_check(ffull, tau = tau)[rows, ]                     # effective follow-up from the full-data fit
    data.frame(dataset = nm, latency = dd, tau = tau, pattern = lab(cure_fraction(f0))[rows], events = sum(d$status),
               p0_pois = a$p0, se_pois = a$se, u_tau_trunc = fc$u_tau, IF_pred_trunc = fc$IF,
               u_tau_full = fcf$u_tau, IF_pred_full = fcf$IF) })) }
T5 <- rbind(trunc("Wilms", top2$Wilms[1], c(1, 2, 3, 5, max(nw$time)), c(5, 8)),
            trunc("BMT", top2$BMT[1], c(1, 1.5, 2, 3, max(bm$time)), 1:3))
T5$IF_obs <- ave(T5$se_pois, T5$dataset, T5$pattern, FUN = function(v) v / v[length(v)])
write.csv(T5, "tables6/truncation_study.csv", row.names = FALSE)

## ---------------- 8. curves for Figure 3 ----------------
kmd <- function(nm, dat, strata) { k <- survfit(as.formula(paste("Surv(time, status) ~", strata)), dat)
  s <- summary(k, censored = TRUE); data.frame(dataset = nm, group = sub(".*=", "", as.character(s$strata)), time = s$time, surv = s$surv) }
write.csv(rbind(kmd("Wilms", nw, "unfav"), kmd("BMT", bm, "grp"), kmd("E1684", e, "trt")), "figdata6/km.csv", row.names = FALSE)
avg <- function(f, dat, by, tt) { S <- pop_survival(f, tt, newdata = dat); S$grp <- rep(as.character(dat[[by]]), each = length(tt))
  aggregate(surv ~ grp + time, S, mean) }
cur <- rbind(
  data.frame(dataset = "Wilms", latency = top2$Wilms[1], avg(LT$Wilms[[top2$Wilms[1]]]$poisson, nw, "unfav", seq(0.02, 18, length.out = 250))),
  data.frame(dataset = "BMT", latency = top2$BMT[1], avg(LT$BMT[[top2$BMT[1]]]$poisson, bm, "grp", seq(0.02, 7.5, length.out = 250))),
  do.call(rbind, lapply(c("lognormal", "gengamma"), function(dd) { p <- pop_survival(LT$E1684[[dd]]$poisson, seq(0.02, 40, length.out = 400), data.frame(trt = 0:1))
    data.frame(dataset = "E1684", latency = dd, grp = as.character(p$trt), time = p$time, surv = p$surv) })))
write.csv(cur, "figdata6/curves.csv", row.names = FALSE)
writeLines(c(sprintf("latentcure %s", VERSION), sprintf("E1684 max follow-up: %.2f years", max(e$time)),
             sprintf("top2 %s: %s", names(top2), sapply(top2, paste, collapse = ", "))), "tables6/notes.txt")
capture.output(sessionInfo(), file = "tables6/sessionInfo.txt")
cat("real6 done\n")
