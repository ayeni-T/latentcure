#!/usr/bin/env Rscript
## Round 7: the simulation studies asked for in the co-authors' reviews, under latentcure 0.4.2.
##   M   mixture-cure truth (m = 1 of the working model) fitted with the Poisson and dispersed promotion-time
##       models: power of the test of the Poisson law and bias of the cure fraction          (Nadarajah 2)
##   L2  local alternatives at n = 10,000 and 20,000                                             (Zhao)
##   A   study S3 settings with AIC-weighted model averaging over 4 latencies x 2 laws: coverage of the
##       averaged, selected-model and envelope intervals                                       (Nadarajah 8)
##   P   joint (shared-latency) analysis of the two arms with n from formula (25)               (Nadarajah 10)
##   C   uniform accrual and exponential dropout, n from (24) with the corresponding K(t)        (Nadarajah 10)
##   Q   simulation search for the n that gives 80% power in dispersed designs, with size        (Zhao)
##   I   predicted, estimated and empirical follow-up inflation on data simulated from the fitted Wilms and
##       BMT models with truncated follow-up                                                    (Nadarajah 5)
##   R   the study T data sets refitted with rho optimized on its own scale, on asinh(rho), with wider bounds
##       and with 10 random starts, against the default fit                                     (Zhao)
##   W   study S1 with lognormal latency, administrative or random censoring                    (Zhao, narrow sims)
##   E   E1684 nonparametric bootstrap (B = 1000, stratified by arm) refitting all eight models: AIC-weighted
##       average with model selection repeated, and the required follow-up tau* with IF       (Nadarajah 8, Zhao)
##       (needs e1684.csv in the working folder)
## Seeds: 20261229 + 1e5 * j + 1e4 * cell + replicate (j = 1..9 for M, L2, A, P, C, Q, I, W, E); study R uses the
## study T seeds of sim6.R (20261224 + 2e5 + 1e4 * cell + replicate), so it refits the same data sets.
## Usage:
##   Rscript sim7.R setup              -> design7_<STUDY>.csv, tasks7_<STUDY>.csv and the sbatch lines
##   Rscript sim7.R test               -> a few replicates of every study, with timings
##   Rscript sim7.R run <STUDY> <TASK> -> results7/<STUDY>_<TASK>.csv
suppressPackageStartupMessages({ library(latentcure); library(survival) })
VERSION <- Sys.getenv("LC_VERSION", "0.4.2"); stopifnot(as.character(packageVersion("latentcure")) == VERSION)
args <- commandArgs(trailingOnly = TRUE)
SIGMA <- 1 / 1.5; F1 <- Surv(time, status) ~ 1; Ft <- Surv(time, status) ~ trt
.lat <- latentcure:::.lat; .nll <- latentcure:::.nll
z975 <- qnorm(0.975)

## ---------------- information with a general censoring survivor K (Theorem 5) ----------------
## parameters (theta0, mu, log-scale term[, rho]) on the z scale; Kz(z) = Pr(C >= exp(mu + sigma z)).
info_K <- function(p0, dist, Kz = function(z) 1, with_rho = FALSE) {
  L <- .lat(dist); th <- -log(p0)
  a <- function(z) { ps <- L$psi(z); A <- rbind(1 / th, ps, z * ps - 1); if (with_rho) A <- rbind(-(2 * L$F(z) - 1) / 2, A); A }
  dens <- function(z) th * exp(-th * L$F(z)) * exp(L$lf(z)) * Kz(z)
  k <- if (with_rho) 4 else 3; I <- matrix(0, k, k)
  for (i in 1:k) for (j in i:k) I[i, j] <- I[j, i] <- integrate(function(z) { A <- a(z); A[i, ] * A[j, ] * dens(z) },
    L$zlim[1], L$zlim[2], subdivisions = 2000L, rel.tol = 1e-9, stop.on.error = FALSE)$value
  I
}
V_K <- function(p0, dist, Kz, law) { I <- info_K(p0, dist, Kz, law == "nb"); p0^2 * solve(I)[if (law == "nb") 2 else 1, if (law == "nb") 2 else 1] }
Kadmin <- function(dist, u) { L <- .lat(dist); zt <- if (u >= 1) Inf else L$q(u); function(z) as.numeric(z <= zt) }
## shared latency (and rho) across arms: V of n^{1/2}(p01_hat - p00_hat) under joint fitting, allocation pi1
V_shared <- function(p00, p01, dist, Kz, law, pi1 = 0.5) {
  I0 <- info_K(p00, dist, Kz, law == "nb"); I1 <- info_K(p01, dist, Kz, law == "nb")
  r <- law == "nb"; k <- nrow(I0); sh <- setdiff(seq_len(k), if (r) 2 else 1); th <- if (r) 2 else 1
  ## joint order: theta00, theta01, shared (mu, sigma[, rho])
  J <- matrix(0, k + 1, k + 1); i0 <- c(1, 2 + seq_along(sh)); i1 <- c(2, 2 + seq_along(sh))
  J[i0, i0] <- J[i0, i0] + (1 - pi1) * I0[c(th, sh), c(th, sh)]
  J[i1, i1] <- J[i1, i1] + pi1 * I1[c(th, sh), c(th, sh)]
  g <- c(p00, -p01, rep(0, length(sh)))                               # d(p01 - p00)/d(theta0j) = -p0j
  drop(t(g) %*% solve(J) %*% g)
}
n_from_V <- function(V, delta, power) ceiling((z975 + qnorm(power))^2 * V / delta^2)
## uniform accrual over [0, a], administrative end at calendar a + f, exponential dropout rate lam (latency time units)
Kaccrual <- function(dist, a, f, lam) function(z) { t <- exp(SIGMA * z); exp(-lam * t) * pmin(pmax((a + f - t) / a, 0), 1) }

## ---------------- designs ----------------
design <- function() {
  M <- expand.grid(p0 = c(0.2, 0.4, 0.5, 0.6), u_tau = c(0.8, 1), n = c(1500, 5000)); M$reps <- 2000; M$chunk <- 250
  L2 <- expand.grid(n = c(10000, 20000), p0 = c(0.2, 0.5), target = c(0.5, 0.8), u_tau = 1)
  L2$rho <- mapply(function(n, p0, pw) (z975 + qnorm(pw)) / sqrt(n * law_test_power(1, 1, p0, 1)$I_eff), L2$n, L2$p0, L2$target)
  L2$reps <- 2000; L2$chunk <- 100
  A <- expand.grid(n = c(50, 200, 1000), p0 = c(0.2, 0.5), u_tau = c(0.9, 1)); A$reps <- 2000; A$chunk <- 100
  P <- expand.grid(p00 = c(0.2, 0.4), delta = c(0.10, 0.15), power = c(0.8, 0.9), u_tau = c(0.8, 0.9, 1),
                   law = c("poisson", "nb"), stringsAsFactors = FALSE)
  P <- rbind(P, expand.grid(p00 = c(0.2, 0.4), delta = 0, power = 0.8, u_tau = c(0.8, 0.9, 1), law = c("poisson", "nb"),
                            stringsAsFactors = FALSE))
  P$n <- mapply(function(a, d, pw, u, l) { V <- V_shared(a, a + ifelse(d == 0, 0.10, d), "weibull", Kadmin("weibull", u), l)
    n_from_V(V, ifelse(d == 0, 0.10, d), pw) }, P$p00, P$delta, P$power, P$u_tau, P$law)
  P$n_separate <- mapply(function(a, d, pw, u, l) cure_n(c(a, a + ifelse(d == 0, 0.10, d)), u_tau = u, power = pw, law = l)$n,
                         P$p00, P$delta, P$power, P$u_tau, P$law)
  P$n <- P$n + P$n %% 2; P$reps <- 2000; P$chunk <- 250
  C <- expand.grid(p00 = c(0.2, 0.4), delta = c(0.10, 0), u_f = c(0.8, 0.9), lam = c(0, 0.1), stringsAsFactors = FALSE)
  L <- .lat("weibull"); C$f <- exp(SIGMA * L$q(C$u_f)); C$a <- C$f
  C$n <- mapply(function(p, f, a, lam) { Kz <- Kaccrual("weibull", a, f, lam)
    n_from_V(V_K(p, "weibull", Kz, "poisson") * 2 + V_K(p + 0.10, "weibull", Kz, "poisson") * 2, 0.10, 0.8) },
    C$p00, C$f, C$a, C$lam)
  C$n_admin <- mapply(function(p, u) cure_n(c(p, p + 0.10), u_tau = u, power = 0.8)$n, C$p00, C$u_f)
  C$n <- C$n + C$n %% 2; C$duration <- C$a + C$f; C$reps <- 2000; C$chunk <- 250
  Q <- expand.grid(p00 = c(0.2, 0.4), delta = c(0.10, 0.15), u_tau = c(0.8, 0.9), mult = c(1.25, 1.5, 2), stringsAsFactors = FALSE)
  Q <- rbind(Q, expand.grid(p00 = c(0.2, 0.4), delta = 0, u_tau = c(0.8, 0.9), mult = c(1.25, 1.5, 2), stringsAsFactors = FALSE))
  Q$n24 <- mapply(function(a, d, u) cure_n(c(a, a + ifelse(d == 0, 0.10, d)), u_tau = u, power = 0.8, law = "nb")$n, Q$p00, Q$delta, Q$u_tau)
  Q$n <- ceiling(Q$n24 * Q$mult); Q$n <- Q$n + Q$n %% 2; Q$reps <- 1000; Q$chunk <- 50
  I <- data.frame(dataset = c("Wilms", "BMT"), reps = 500, chunk = 20)
  R <- expand.grid(n = c(50, 100), p0 = c(0.2, 0.5), cens = c("fixed", "km"), u_tau = 1, rho = 0, stringsAsFactors = FALSE)
  R$T_cell <- seq_len(nrow(R)); R$reps <- 2000; R$chunk <- 250
  W <- expand.grid(n = c(50, 200, 1000), p0 = c(0.2, 0.5), u_tau = c(0.8, 0.9, 1), cens = c("admin", "uniform"),
                   stringsAsFactors = FALSE); W$reps <- 2000; W$chunk <- 500
  E <- data.frame(dataset = "E1684", reps = 1000, chunk = 20)
  lst <- list(M = M, L2 = L2, A = A, P = P, C = C, Q = Q, I = I, R = R, W = W, E = E)
  lapply(lst, function(d) { d$cell <- seq_len(nrow(d)); d })
}
tasks <- function(d) do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
  k <- ceiling(d$reps[i] / d$chunk[i])
  data.frame(cell = d$cell[i], chunk = seq_len(k), from = (seq_len(k) - 1) * d$chunk[i] + 1, to = pmin(seq_len(k) * d$chunk[i], d$reps[i]))
}))
SEEDJ <- c(M = 1, L2 = 2, A = 3, P = 4, C = 5, Q = 6, I = 7, W = 8, E = 9)

## ---------------- helpers ----------------
fit2 <- function(d, dist, starts = 3) {
  f0 <- try(fit_cure(F1, data = d, dist = dist, law = "poisson", starts = starts), silent = TRUE)
  f1 <- if (inherits(f0, "try-error")) f0 else
    try(fit_cure(F1, data = d, dist = dist, law = "nb", starts = starts, init = c(0.01, f0$par)), silent = TRUE)
  list(f0 = f0, f1 = f1)
}
single_out <- function(ff, d) {
  out <- c(events = sum(d$status), p0_pois = NA, se_pois = NA, lo_pois = NA, hi_pois = NA, p0_work = NA, se_work = NA,
           lo_work = NA, hi_work = NA, rho_hat = NA, atb = NA, ll0 = NA, ll1 = NA, LRT = NA, conv0 = NA, conv1 = NA)
  if (!inherits(ff$f0, "try-error")) { a <- cure_fraction(ff$f0)
    out[c("p0_pois", "se_pois", "lo_pois", "hi_pois", "conv0", "ll0")] <- c(a$p0, a$se, a$lower, a$upper, ff$f0$convergence, ff$f0$loglik) }
  if (!inherits(ff$f1, "try-error")) { b <- cure_fraction(ff$f1)
    out[c("p0_work", "se_work", "lo_work", "hi_work", "conv1", "rho_hat", "ll1")] <-
      c(b$p0, b$se, b$lower, b$upper, ff$f1$convergence, ff$f1$rho, ff$f1$loglik)
    out["atb"] <- as.numeric(isTRUE(ff$f1$rho_at_bound)) }
  if (!inherits(ff$f0, "try-error") && !inherits(ff$f1, "try-error")) out["LRT"] <- max(2 * (ff$f1$loglik - ff$f0$loglik), 0)
  out
}
two_arm <- function(n, p00, p01, sim) {          # sim(nn, p0) returns a data set for one arm
  n1 <- n / 2; n0 <- n - n1
  d0 <- sim(n0, p00); d1 <- sim(n1, p01); d0$trt <- 0; d1$trt <- 1; rbind(d0, d1)
}

## ---------------- one replicate per study ----------------
rep_M <- function(k) { d <- rcure(k$n, k$p0, k$p0 - 1, "weibull", 0, SIGMA, k$u_tau); single_out(fit2(d, "weibull", 3), d) }
rep_L2 <- function(k) { d <- rcure(k$n, k$p0, k$rho, "weibull", 0, SIGMA, k$u_tau); single_out(fit2(d, "weibull", 2), d) }
LATS <- c("weibull", "lognormal", "loglogistic", "gengamma")
rep_A <- function(k) {
  d <- rcure(k$n, k$p0, 0, "lognormal", 0, SIGMA, k$u_tau)
  rows <- list()
  for (lat in LATS) { ff <- fit2(d, lat, if (lat == "gengamma") 4 else 3)
    for (lw in c("poisson", "nb")) { f <- if (lw == "poisson") ff$f0 else ff$f1
      if (inherits(f, "try-error") || f$convergence != 0) next
      a <- cure_fraction(f); if (!is.finite(a$se)) next
      rows[[length(rows) + 1]] <- data.frame(lat = lat, law = lw, aic = -2 * f$loglik + 2 * length(f$par), p0 = a$p0, se = a$se,
                                             lo = a$lower, hi = a$upper) } }
  out <- c(events = sum(d$status), models = length(rows), p0_avg = NA, se_avg = NA, cover_avg = NA, cover_avg_cloglog = NA,
           p0_sel = NA, cover_sel = NA, sel_lat = NA, sel_law = NA, env2_lo = NA, env2_hi = NA, cover_env2 = NA,
           envall_lo = NA, envall_hi = NA, cover_envall = NA, width_avg = NA, width_sel = NA, width_env2 = NA)
  if (length(rows) == 0) return(out)
  r <- do.call(rbind, rows); dA <- r$aic - min(r$aic); w <- exp(-dA / 2); w <- w / sum(w)
  pa <- sum(w * r$p0); sa <- sum(w * sqrt(r$se^2 + (r$p0 - pa)^2))         # Buckland et al. (1997)
  ## averaged interval on the cloglog scale: average of the transformed limits with the same weights
  cl <- function(p) log(-log(p)); icl <- function(x) exp(-exp(x))
  lo_c <- icl(sum(w * cl(r$lo))); hi_c <- icl(sum(w * cl(r$hi)))     # cl() is decreasing in p
  s <- which.min(r$aic); e2 <- dA <= 2
  out[] <- c(sum(d$status), nrow(r), pa, sa, as.numeric(abs(pa - k$p0) <= z975 * sa), as.numeric(lo_c <= k$p0 & k$p0 <= hi_c),
             r$p0[s], as.numeric(r$lo[s] <= k$p0 & k$p0 <= r$hi[s]), match(r$lat[s], LATS), match(r$law[s], c("poisson", "nb")),
             min(r$lo[e2]), max(r$hi[e2]), as.numeric(min(r$lo[e2]) <= k$p0 & k$p0 <= max(r$hi[e2])),
             min(r$lo), max(r$hi), as.numeric(min(r$lo) <= k$p0 & k$p0 <= max(r$hi)),
             2 * z975 * sa, r$hi[s] - r$lo[s], max(r$hi[e2]) - min(r$lo[e2]))
  out
}
sim_arm <- function(u) function(nn, p0) rcure(nn, p0, 0, "weibull", 0, SIGMA, u)
rep_P <- function(k) {
  d <- two_arm(k$n, k$p00, k$p00 + k$delta, sim_arm(k$u_tau))
  f <- try(fit_cure(Ft, ~ 1, data = d, law = k$law, starts = 2), silent = TRUE)
  if (inherits(f, "try-error")) return(c(diff = NA, se = NA, reject = NA, cover = NA, conv = 1, atb = NA))
  cc <- cure_contrast(f, data.frame(trt = 0:1))$contrast[1, ]
  c(diff = cc$estimate, se = cc$se, reject = as.numeric(abs(cc$estimate / cc$se) > z975),
    cover = as.numeric(abs(cc$estimate - k$delta) <= z975 * cc$se), conv = f$convergence,
    atb = if (k$law == "nb") as.numeric(isTRUE(f$rho_at_bound)) else NA)
}
sim_accrual <- function(k) function(nn, p0) {
  d <- rcure(nn, p0, 0, "weibull", 0, SIGMA, 1)                       # u_tau = 1: no administrative censoring
  t <- ifelse(d$status == 1, d$time, Inf)
  cadm <- k$a + k$f - runif(nn, 0, k$a); cdr <- if (k$lam > 0) rexp(nn, k$lam) else rep(Inf, nn); cc <- pmin(cadm, cdr)
  data.frame(time = pmin(t, cc), status = as.integer(t <= cc))
}
est_arm <- function(d, law, starts = 2) { f <- try(fit_cure(F1, data = d, law = law, starts = starts), silent = TRUE)
  if (inherits(f, "try-error")) c(NA, NA, 1) else { a <- cure_fraction(f); c(a$p0, a$se, f$convergence) } }
rep_sep <- function(n, p00, p01, delta, law, sim) {
  n1 <- n / 2; n0 <- n - n1; a0 <- est_arm(sim(n0, p00), law); a1 <- est_arm(sim(n1, p01), law)
  dif <- a1[1] - a0[1]; se <- sqrt(a0[2]^2 + a1[2]^2)
  c(diff = dif, se = se, reject = as.numeric(abs(dif / se) > z975), cover = as.numeric(abs(dif - delta) <= z975 * se), conv = max(a0[3], a1[3]))
}
rep_C <- function(k) rep_sep(k$n, k$p00, k$p00 + k$delta, k$delta, "poisson", sim_accrual(k))
rep_Q <- function(k) rep_sep(k$n, k$p00, k$p00 + k$delta, k$delta, "nb", sim_arm(k$u_tau))
## study I: fitted Wilms (lognormal) and BMT (Weibull) Poisson models; censoring from the reverse Kaplan-Meier
real_data <- function() {
  data(nwtco, package = "survival", envir = environment()); data(bmt, package = "KMsurv", envir = environment())
  nw <- data.frame(time = nwtco$edrel / 365.25, status = nwtco$rel, unfav = as.integer(nwtco$histol == 2),
                   stage = factor(nwtco$stage, levels = 1:4))
  bm <- data.frame(time = bmt$t2 / 365.25, status = bmt$d3, grp = factor(bmt$group, levels = 1:3, labels = c("ALL", "AML-low", "AML-high")))
  list(Wilms = list(d = nw, f = Surv(time, status) ~ unfav + stage, l = ~ unfav + stage, dist = "lognormal", taus = c(1, 2, 3, 5)),
       BMT = list(d = bm, f = Surv(time, status) ~ grp, l = ~ grp, dist = "weibull", taus = c(1, 1.5, 2, 3)))
}
RD <- NULL; FIT0 <- list()
rep_I <- function(k) {
  if (is.null(RD)) RD <<- real_data()
  s <- RD[[k$dataset]]
  if (is.null(FIT0[[k$dataset]])) FIT0[[k$dataset]] <<- fit_cure(s$f, s$l, s$d, s$dist, "poisson", starts = 8)
  f0 <- FIT0[[k$dataset]]; L <- .lat(s$dist); p <- f0$par
  g <- p[grep("^cure:", names(p))]; b <- p[grep("^lat:", names(p))]; sg <- exp(p["log(sigma)"])
  th <- exp(drop(f0$Xc %*% g)); mu <- drop(f0$Xl %*% b); nn <- nrow(s$d)
  G <- -log(runif(nn)) / th; t <- rep(Inf, nn); sus <- G < 1; t[sus] <- exp(mu[sus] + sg * L$q(G[sus]))
  cc <- latentcure:::.rcens_km(s$d$time, s$d$status)
  dd <- s$d; dd$time <- pmin(t, cc); dd$status <- as.integer(t <= cc)
  key <- apply(cbind(f0$Xc, f0$Xl), 1, paste, collapse = ","); pats <- unique(key)
  res <- list()
  for (tau in c(s$taus, Inf)) {
    dt <- dd; if (is.finite(tau)) { dt$status <- as.integer(dt$status == 1 & dt$time <= tau); dt$time <- pmin(dt$time, tau) }
    na <- data.frame(tau = tau, pattern = seq_along(pats), p0 = NA_real_, se = NA_real_,     # fixed layout:
                     u_trunc = NA_real_, IF_pred = NA_real_, conv = NA_real_)               # every rep, every tau
    f <- try(fit_cure(s$f, s$l, dt, s$dist, "poisson", starts = 3, init = f0$par), silent = TRUE)
    r1 <- if (inherits(f, "try-error")) na else try({
      cf <- cure_fraction(f)
      kf <- apply(cbind(f$Xc, f$Xl), 1, paste, collapse = ","); first <- !duplicated(kf)
      m <- match(pats, kf[first])
      fc <- try(followup_check(f, tau = if (is.finite(tau)) tau else NULL), silent = TRUE)  # IF can fail at u near 0
      data.frame(tau = tau, pattern = seq_along(pats), p0 = cf$p0[m], se = cf$se[m],
                 u_trunc = if (inherits(fc, "try-error")) NA_real_ else fc$u_tau[m],
                 IF_pred = if (inherits(fc, "try-error")) NA_real_ else fc$IF[m], conv = f$convergence) }, silent = TRUE)
    res[[length(res) + 1]] <- if (inherits(r1, "try-error")) na else r1
  }
  r <- do.call(rbind, res); setNames(unlist(lapply(seq_len(nrow(r)), function(i) r[i, ])),
    unlist(lapply(seq_len(nrow(r)), function(i) paste0(names(r), "_", i))))
}
## study R: same data as study T; alternative parameterizations of the dispersion
nll_rho <- function(par, f0) { r <- par[1]; if (r <= -1 + 1e-8) return(1e10)          # rho on its own scale
  .nll(c(log1p(r), par[-1]), f0$time, f0$status, f0$Xc, f0$Xl, f0$dist, FALSE, bounds = c(-50, 50)) }
nll_asinh <- function(par, f0) { r <- sinh(par[1]); if (r <= -1 + 1e-8) return(1e10)  # asinh(rho)
  .nll(c(log1p(r), par[-1]), f0$time, f0$status, f0$Xc, f0$Xl, f0$dist, FALSE, bounds = c(-50, 50)) }
rep_R <- function(k) {
  d <- rcure(k$n, k$p0, k$rho, "weibull", 0, SIGMA, k$u_tau)            # same call as sim6.R rep_T
  out <- c(events = sum(d$status))
  f0 <- try(fit_cure(F1, data = d, law = "poisson", starts = 1), silent = TRUE)
  if (inherits(f0, "try-error")) return(out)
  out["ll0"] <- f0$loglik
  fd <- try(fit_cure(F1, data = d, law = "nb", starts = 1, init = c(0.01, f0$par)), silent = TRUE)
  fw <- try(fit_cure(F1, data = d, law = "nb", starts = 1, init = c(0.01, f0$par), bounds = c(-20, 30)), silent = TRUE)
  fm <- try(fit_cure(F1, data = d, law = "nb", starts = 10, init = c(0.01, f0$par)), silent = TRUE)
  get <- function(f, nm) if (inherits(f, "try-error")) setNames(rep(NA, 4), paste0(c("ll1_", "rho_", "atb_", "p0_"), nm)) else
    setNames(c(f$loglik, f$rho, as.numeric(isTRUE(f$rho_at_bound)), cure_fraction(f)$p0), paste0(c("ll1_", "rho_", "atb_", "p0_"), nm))
  out <- c(out, get(fd, "default"), get(fw, "wide"), get(fm, "multi"))
  for (alt in c("rho", "asinh")) {
    s0 <- c(if (alt == "rho") 0.01 else asinh(0.01), f0$par)
    o <- try(optim(s0, if (alt == "rho") nll_rho else nll_asinh, f0 = f0, method = "BFGS", control = list(maxit = 2000, reltol = 1e-12)), silent = TRUE)
    if (inherits(o, "try-error")) { out[paste0(c("ll1_", "rho_"), alt)] <- NA; next }
    rr <- if (alt == "rho") o$par[1] else sinh(o$par[1])
    th <- exp(o$par[2]); out[paste0(c("ll1_", "rho_", "conv_", "p0_"), alt)] <- c(-o$value, rr, o$convergence, exp(-th))
  }
  out
}
rep_W <- function(k) { d <- rcure(k$n, k$p0, 0, "lognormal", 0, SIGMA, k$u_tau, cens = k$cens); single_out(fit2(d, "lognormal", 3), d) }
E1684 <- NULL
rep_E <- function(k) {
  if (is.null(E1684)) { e <- read.csv("e1684.csv"); e <- e[complete.cases(e[, c("FAILTIME", "FAILCENS", "TRT")]), ]
    E1684 <<- data.frame(time = e$FAILTIME, status = e$FAILCENS, trt = e$TRT) }
  e <- E1684; i <- unlist(lapply(split(seq_len(nrow(e)), e$trt), function(ix) ix[sample.int(length(ix), replace = TRUE)]))
  d <- e[i, ]; nd <- data.frame(trt = 0:1); out <- c()
  for (lat in LATS) {
    lt <- try(law_test(Ft, ~ trt, d, lat, starts = 3, quiet = TRUE), silent = TRUE)
    for (lw in c("poisson", "nb")) { tag <- paste0(lat, "_", lw)
      f <- if (inherits(lt, "try-error")) NULL else if (lw == "poisson") lt$poisson else lt$nb
      if (is.null(f)) { out[paste0(c("aic_", "dp0_", "dS5_", "atb_"), tag)] <- NA; next }
      X <- latentcure:::.Xboth(f, nd); pc <- cure_fraction(f, nd)$p0
      s5 <- vapply(1:2, function(j) latentcure:::.spop(f$par, f, X$Xc[j, ], X$Xl[j, ], 5), numeric(1))
      out[paste0(c("aic_", "dp0_", "dS5_", "atb_"), tag)] <- c(-2 * f$loglik + 2 * length(f$par), pc[2] - pc[1], s5[2] - s5[1],
                                                                 if (lw == "nb") as.numeric(isTRUE(f$rho_at_bound)) else 0)
      if (lw == "poisson") {
        r <- try(followup_required(c = c(0.10, 0.25), fit = f, newdata = data.frame(trt = 0)), silent = TRUE)
        fc <- try(followup_check(f), silent = TRUE)
        out[paste0(c("tau10_", "tau25_", "u10_", "IF_obs_", "u_obs_"), lat)] <-
          c(if (inherits(r, "try-error")) c(NA, NA, NA) else c(r$tau, r$u_tau[1]),
            if (inherits(fc, "try-error")) c(NA, NA) else c(fc$IF[fc$trt == 0][1], fc$u_tau[fc$trt == 0][1])) } } }
  out
}
REP <- list(M = rep_M, L2 = rep_L2, A = rep_A, P = rep_P, C = rep_C, Q = rep_Q, I = rep_I, R = rep_R, W = rep_W, E = rep_E)

## ---------------- tasks ----------------
bind_rows <- function(res) { nm <- unique(unlist(lapply(res, names))); do.call(rbind, lapply(res, function(v) setNames(v[nm], nm))) }
run_task <- function(study, task, reps_override = NULL) {
  des <- design()[[study]]; tk <- tasks(des)[task, ]; k <- des[des$cell == tk$cell, ]
  idx <- if (is.null(reps_override)) tk$from:tk$to else tk$from + seq_len(reps_override) - 1
  base <- if (study == "R") 20261224 + 100000 * 2 + 10000 * k$T_cell else 20261229 + 100000 * SEEDJ[[study]] + 10000 * k$cell
  res <- lapply(idx, function(r) { set.seed(base + r); REP[[study]](k) })
  data.frame(k[rep(1, length(idx)), ], rep = idx, bind_rows(res), row.names = NULL, check.names = FALSE)
}

if (length(args) == 0 || args[1] == "setup") {
  des <- design(); tl <- c(M = "06:00:00", L2 = "12:00:00", A = "12:00:00", P = "08:00:00", C = "04:00:00", Q = "24:00:00",
                           I = "12:00:00", R = "02:00:00", W = "04:00:00", E = "06:00:00")
  for (s in names(des)) { write.csv(des[[s]], sprintf("design7_%s.csv", s), row.names = FALSE)
    tk <- tasks(des[[s]]); write.csv(tk, sprintf("tasks7_%s.csv", s), row.names = FALSE)
    cat(sprintf("sbatch --array=1-%d%%150 --time=%s run_sim7.slurm %s     # %d cells\n", nrow(tk), tl[[s]], s, nrow(des[[s]]))) }
} else if (args[1] == "test") {
  cat("latentcure", as.character(packageVersion("latentcure")), "\n")
  des <- design()
  for (s in names(des)) { tk <- tasks(des[[s]])
    for (i in unique(c(1, nrow(tk)))) { tt <- system.time(o <- run_task(s, i, reps_override = 1))
      cat(sprintf("study %s task %d (cell %d): %.1f s for %d reps, %d columns\n", s, i, tk$cell[i], tt[3], nrow(o), ncol(o))) } }
} else if (args[1] == "run") {
  study <- args[2]; task <- as.integer(args[3]); dir.create("results7", showWarnings = FALSE)
  o <- run_task(study, task)
  write.csv(o, sprintf("results7/%s_%04d.csv", study, task), row.names = FALSE)
  cat("done", study, task, nrow(o), "reps, latentcure", as.character(packageVersion("latentcure")), "\n")
}
