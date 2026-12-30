#!/usr/bin/env Rscript
## Round-7 local analyses, part 2 (latentcure 0.4.2):
##  (d) Nadarajah 9: nonparametric sufficient-follow-up tests (Maller-Zhou alpha_n test; Xie, Escobar-Bach and
##      Van Keilegom 2024 extreme-value test with naive bootstrap, B = 1000) for Wilms, BMT and E1684, beside
##      u_tau from all eight parametric models, and a flexible-parametric spline cure benchmark (rstpm2).
##  (e) Nadarajah 8: E1684 AIC weights over the eight models, model-averaged cure-fraction and 5-year survival
##      differences with Buckland SE and envelope. (The bootstrap that repeats model selection is study E of sim7.R.)
## Usage: Rscript local8.R <e1684.csv> <outdir>
suppressMessages({ library(latentcure); library(survival); library(rstpm2) })
a <- commandArgs(TRUE); dir.create(a[2], showWarnings = FALSE); out <- function(x) file.path(a[2], x)
set.seed(20261229)

data(nwtco, package = "survival"); data(bmt, package = "KMsurv")
nw <- data.frame(time = nwtco$edrel / 365.25, status = nwtco$rel,
                 unfav = as.integer(nwtco$histol == 2), stage = factor(nwtco$stage, levels = 1:4))
bm <- data.frame(time = bmt$t2 / 365.25, status = bmt$d3,
                 grp = factor(bmt$group, levels = 1:3, labels = c("ALL", "AML-low", "AML-high")))
e <- read.csv(a[1]); e <- e[complete.cases(e[, c("FAILTIME", "FAILCENS", "TRT")]), ]
e <- data.frame(time = e$FAILTIME, status = e$FAILCENS, trt = e$TRT)
spec <- list(Wilms = list(f = Surv(time, status) ~ unfav + stage, l = ~ unfav + stage, d = nw, g = "unfav"),
             BMT   = list(f = Surv(time, status) ~ grp, l = ~ grp, d = bm, g = "grp"),
             E1684 = list(f = Surv(time, status) ~ trt, l = ~ trt, d = e, g = "trt"))
LATS <- c("weibull", "lognormal", "loglogistic", "gengamma")

## ---------- (d) nonparametric tests ----------
Fkm <- function(t, d) { s <- survfit(Surv(t, d) ~ 1); function(x) 1 - summary(s, times = pmax(x, 0), extend = TRUE)$surv }
mz <- function(t, d) {                          # Maller-Zhou (1996) alpha_n test of H0: insufficient follow-up
  n <- length(t); tn <- max(t); tk <- max(t[d == 1])
  q <- sum(d == 1 & t > 2 * tk - tn & t <= tk) / n
  c(t_max = tn, t_event_max = tk, q_n = q, alpha_n = (1 - q)^n) }
xie_T <- function(t, d) {                       # Xie et al. (2024) T_n = p_G(eps) - p_n, H0: sufficient follow-up
  tn <- max(t); tk <- max(t[d == 1]); F <- Fkm(t, d)
  eps <- if (2 * (tn - tk) < tn) 9 / 8 * tn - tk / 4 else tn
  F0 <- F(tn); F1 <- F(tn - eps); F2 <- F(tn - eps / 2); den <- 2 * F2 - F1 - F0
  pG <- if (abs(den) < 1e-12) NA else min(F1 + (F2 - F1)^2 / den, 1)
  Tn <- if (is.na(pG) || pG < F0) 0 else pG - F0
  c(eps = eps, p_n = F0, p_G = ifelse(is.na(pG), F0, max(pG, F0)), T_n = Tn) }
xie <- function(t, d, B = 1000) {
  T0 <- xie_T(t, d); n <- length(t)
  Tb <- replicate(B, { i <- sample.int(n, replace = TRUE); xie_T(t[i], d[i])["T_n"] })
  c(T0, p_value = mean(Tb - T0["T_n"] >= T0["T_n"]), crit95 = unname(quantile(Tb - T0["T_n"], 0.95))) }

NP <- list()
for (nm in names(spec)) { s <- spec[[nm]]; d <- s$d; grp <- if (nm == "BMT") as.character(d$grp) else as.character(d[[s$g]])
  for (gv in c("all", sort(unique(grp)))) { ix <- if (gv == "all") rep(TRUE, nrow(d)) else grp == gv
    NP[[length(NP) + 1]] <- data.frame(dataset = nm, group = paste0(if (gv == "all") "" else paste0(s$g, "="), gv),
      n = sum(ix), events = sum(d$status[ix]), t(mz(d$time[ix], d$status[ix])), t(xie(d$time[ix], d$status[ix]))) } }
NP <- do.call(rbind, NP); rownames(NP) <- NULL
NP$MZ_sufficient <- NP$alpha_n < 0.05; NP$Xie_reject_sufficient <- NP$p_value < 0.05
write.csv(NP, out("followup_tests_np.csv"), row.names = FALSE); cat("(d) tests\n"); print(NP, digits = 3)

## u_tau under each of the eight models, by covariate pattern
FIT <- list(); UT <- list()
for (nm in names(spec)) { s <- spec[[nm]]
  for (dd in LATS) { lt <- law_test(s$f, s$l, s$d, dd, starts = 8, quiet = TRUE); FIT[[nm]][[dd]] <- lt
    for (lw in c("poisson", "nb")) { f <- lt[[lw]]; fc <- followup_check(f)
      UT[[length(UT) + 1]] <- data.frame(dataset = nm, latency = dd, law = lw,
        AIC = -2 * f$loglik + 2 * length(f$par), pattern = seq_len(nrow(fc)), n = fc$n, events = fc$events,
        tau = fc$tau, p0 = fc$p0, u_tau = fc$u_tau, IF = fc$IF) } } }
UT <- do.call(rbind, UT); UT$dAIC <- ave(UT$AIC, UT$dataset, FUN = function(x) x - min(x))
write.csv(UT, out("u_tau_eight_models.csv"), row.names = FALSE)
cat("(d) u_tau range by dataset\n"); print(aggregate(u_tau ~ dataset + law, UT, range), digits = 3)

## Spline (Royston-Parmar) cure benchmark, rstpm2 cure = TRUE, df 3 and 4
SP <- list()
for (nm in names(spec)) { s <- spec[[nm]]; d <- s$d
  nd <- unique(d[, all.vars(s$l), drop = FALSE]); tmax <- max(d$time)
  for (df in 3:4) { fit <- try(stpm2(s$f, data = d, df = df, cure = TRUE), silent = TRUE)
    if (inherits(fit, "try-error")) next
    pr <- predict(fit, newdata = transform(nd, time = 10 * tmax), type = "surv", se.fit = TRUE)
    SP[[length(SP) + 1]] <- data.frame(dataset = nm, df = df, AIC = AIC(fit), pattern = apply(nd, 1, function(r) paste(names(nd), trimws(r), sep = "=", collapse = ",")), p0 = pr$Estimate,
                                       lower = pr$lower, upper = pr$upper, row.names = NULL) } }
SP <- do.call(rbind, SP); write.csv(SP, out("spline_cure.csv"), row.names = FALSE); cat("(d) splines\n"); print(SP, digits = 3)

## ---------- (e) E1684 model averaging ----------
nd <- data.frame(trt = 0:1); AV <- list()
for (dd in LATS) for (lw in c("poisson", "nb")) { f <- FIT$E1684[[dd]][[lw]]
  cc <- cure_contrast(f, nd)$contrast; sc <- survival_contrast(f, nd, times = 5)
  sc <- sc[sc$quantity == "survival", ]
  AV[[length(AV) + 1]] <- data.frame(latency = dd, law = lw, AIC = -2 * f$loglik + 2 * length(f$par),
    rho_at_bound = isTRUE(f$rho_at_bound), dp0 = cc$estimate[1], se_dp0 = cc$se[1],
    dS5 = sc$difference, se_dS5 = sc$se) }
AV <- do.call(rbind, AV); AV$dAIC <- AV$AIC - min(AV$AIC); AV$w <- exp(-AV$dAIC / 2) / sum(exp(-AV$dAIC / 2))
z <- qnorm(0.975)
ma <- function(est, se) { m <- sum(AV$w * est); s <- sum(AV$w * sqrt(se^2 + (est - m)^2))
  c(estimate = m, se_buckland = s, lower = m - z * s, upper = m + z * s,
    env_lower = min(est - z * se), env_upper = max(est + z * se), range_lower = min(est), range_upper = max(est)) }
MA <- rbind(cure_fraction_difference = ma(AV$dp0, AV$se_dp0), survival5_difference = ma(AV$dS5, AV$se_dS5))
write.csv(AV, out("e1684_model_weights.csv"), row.names = FALSE)
write.csv(data.frame(quantity = rownames(MA), MA), out("e1684_model_average.csv"), row.names = FALSE)
cat("(e)\n"); print(AV, digits = 3); print(MA, digits = 3)
writeLines(capture.output(sessionInfo()), out("sessionInfo_local8.txt"))

## ---------- (d, cont.) spline cure benchmark: E1684 treatment contrasts with delta-method intervals ----------
SC <- list()
for (df in 3:4) { fit <- stpm2(Surv(time, status) ~ trt, data = e, df = df, cure = TRUE)
  big <- 10 * max(e$time)
  for (q in c("p0", "S2", "S5", "S9")) { tt <- switch(q, p0 = big, S2 = 2, S5 = 5, S9 = 9)
    pr <- predictnl(fit, function(obj, newdata = NULL) predict(obj, newdata = data.frame(trt = 1, time = tt), type = "surv") -
                                                       predict(obj, newdata = data.frame(trt = 0, time = tt), type = "surv"))
    SC[[length(SC) + 1]] <- data.frame(df = df, quantity = q, time = tt, difference = pr$fit, se = sqrt(pr$se.fit^2),
                                       lower = pr$fit - qnorm(0.975) * pr$se.fit, upper = pr$fit + qnorm(0.975) * pr$se.fit) } }
SC <- do.call(rbind, SC); write.csv(SC, out("spline_contrast_e1684.csv"), row.names = FALSE); print(SC, digits = 3)
