#!/usr/bin/env Rscript
## Round 7, analyses that need no cluster (latentcure 0.4.2):
##  (a) latency-family design table and required sample size against calendar follow-up (E1684 fits)  Nadarajah 3
##  (b) mixture truth, promotion-time fit: Kullback-Leibler sample size and limiting cure fraction     Nadarajah 2
##  (c) E1684 cure fractions profiled over a grid of the dispersion rho                                 Nadarajah 12
##  (g) expected (Theorem 5) against observed information at the Poisson fits                          Zhao
##  (i) accrual and dropout in the design formula; cure fraction, 5-year survival and RMST endpoints    Nadarajah 10
## Usage: Rscript local7.R <e1684.csv> <output folder>
suppressPackageStartupMessages({ library(latentcure); library(survival) })
stopifnot(as.character(packageVersion("latentcure")) == "0.4.2")
a <- commandArgs(TRUE); OUT <- a[2]; dir.create(OUT, FALSE, TRUE)
set.seed(20261229)   # the fits use random starting values; fixed so that reruns reproduce the stored outputs
.lat <- latentcure:::.lat; .nll <- latentcure:::.nll; .lhS <- latentcure:::.lhS; .blocks <- latentcure:::.blocks
SIGMA <- 1 / 1.5; z975 <- qnorm(0.975); dists <- c("weibull", "lognormal", "loglogistic", "gengamma")
e <- read.csv(a[1]); e <- e[complete.cases(e[, c("FAILTIME", "FAILCENS", "TRT")]), ]
e <- data.frame(time = e$FAILTIME, status = e$FAILCENS, trt = e$TRT)
Fe <- Surv(time, status) ~ trt
FIT <- lapply(setNames(dists, dists), function(d) law_test(Fe, ~ trt, e, d, starts = 8, quiet = TRUE))

## ---------------- (a) latency-family design table ----------------
A1 <- do.call(rbind, lapply(c("weibull", "lognormal", "loglogistic"), function(d) do.call(rbind, lapply(c("poisson", "nb"), function(lw) {
  if (d == "loglogistic" && lw == "nb") return(NULL)
  do.call(rbind, lapply(c(0.2, 0.4, 0.6), function(p) do.call(rbind, lapply(c(0.7, 0.8, 0.9, 0.95, 1), function(u)
    data.frame(latency = d, law = lw, p00 = p, delta = 0.10, u_tau = u,
               IF = followup_inflation(p, u, d, lw)$IF, n = cure_n(c(p, p + 0.10), u_tau = u, dist = d, law = lw)$n))))) }))))
write.csv(A1, file.path(OUT, "design_latency_family.csv"), row.names = FALSE)
## calendar follow-up: the four Poisson fits to E1684, all calibrated to the same observed relapse-free survival
A2 <- do.call(rbind, lapply(dists, function(d) { f <- FIT[[d]]$poisson
  b <- .blocks(ncol(f$Xc), ncol(f$Xl), TRUE, d == "gengamma"); L <- .lat(d, f$Q)
  p00 <- exp(-exp(f$par[b$cure][1])); mu0 <- f$par[b$lat][1]; s <- exp(f$par[b$lsig])
  S2 <- exp(.lhS(f$par, c(2, 5), cbind(1, c(0, 0)), cbind(1, c(0, 0)), d, TRUE)$lS)
  do.call(rbind, lapply(c(3, 5, 7, 10, 15, 20, 30), function(T) { u <- L$F((log(T) - mu0) / s)
    data.frame(latency = d, p00 = p00, S2 = S2[1], S5 = S2[2], years = T, u_tau = u,
               IF = followup_inflation(p00, min(u, 1), d, Q = f$Q)$IF,
               n_delta10 = cure_n(c(p00, p00 + 0.10), u_tau = min(u, 1), dist = d, Q = f$Q)$n) })) }))
write.csv(A2, file.path(OUT, "design_calendar.csv"), row.names = FALSE)
cat("(a) done\n"); print(A2[A2$years %in% c(5, 10, 15), ], digits = 3)

## ---------------- (b) mixture truth fitted with the Poisson promotion-time model ----------------
## log-time y; truth S = 1 - (1 - p0) G(y), G Weibull with location 0 and scale SIGMA; fit S = exp{-th G((y - m)/s)}.
L <- .lat("weibull")
kl_mix <- function(p0, u) {
  ytau <- if (u >= 1) Inf else SIGMA * L$q(u)
  ft <- function(y) (1 - p0) * exp(L$lf(y / SIGMA)) / SIGMA
  St <- if (is.finite(ytau)) 1 - (1 - p0) * u else p0
  kl <- function(q) { th <- exp(q[1]); m <- q[2]; s <- exp(q[3])
    lff <- function(y) log(th) + L$lf((y - m) / s) - log(s) - th * L$F((y - m) / s)
    lo <- SIGMA * L$zlim[1]; hi <- if (is.finite(ytau)) ytau else SIGMA * L$zlim[2]
    i1 <- integrate(function(y) ft(y) * (log(ft(y)) - lff(y)), lo, hi, subdivisions = 2000L, rel.tol = 1e-10)$value
    Sf <- if (is.finite(ytau)) exp(-th * L$F((ytau - m) / s)) else exp(-th)
    i1 + St * (log(St) - log(Sf)) }
  o <- optim(c(log(-log(p0)), 0, log(SIGMA)), kl, method = "BFGS", control = list(reltol = 1e-14, maxit = 5000))
  lam80 <- uniroot(function(l) pchisq(qchisq(0.95, 1), 1, ncp = l, lower.tail = FALSE) - 0.8, c(0.1, 50))$root
  data.frame(p0 = p0, u_tau = u, KL = o$value, n80 = ceiling(lam80 / (2 * o$value)), p0_fit = exp(-exp(o$par[1])),
             bias = exp(-exp(o$par[1])) - p0, conv = o$convergence)
}
B1 <- do.call(rbind, lapply(c(1, 0.9, 0.8), function(u) do.call(rbind, lapply(c(0.2, 0.4, 0.5, 0.6), kl_mix, u = u))))
write.csv(B1, file.path(OUT, "mixture_kl.csv"), row.names = FALSE); cat("(b) done\n"); print(B1, digits = 4)

## ---------------- (c) E1684 cure fractions profiled over rho ----------------
prof_rho <- function(d, rhos) { f1 <- FIT[[d]]$nb; f0 <- FIT[[d]]$poisson
  b <- .blocks(ncol(f1$Xc), ncol(f1$Xl), FALSE, d == "gengamma")
  do.call(rbind, lapply(rhos, function(r) { lr <- log1p(r)
    nl <- function(q) .nll(c(lr, q), f1$time, f1$status, f1$Xc, f1$Xl, d, FALSE, bounds = c(-50, 50))
    best <- NULL; for (st in list(f1$par[-1], f0$par)) { o <- try(optim(st, nl, method = "BFGS", control = list(maxit = 3000, reltol = 1e-12)), silent = TRUE)
      if (!inherits(o, "try-error") && (is.null(best) || o$value < best$value)) best <- o }
    H <- optimHess(best$par, nl); V <- tryCatch(solve(H), error = function(e) NULL)
    g <- best$par[b$cure - 1]; th <- exp(c(g[1], g[1] + g[2])); p <- exp(-th)
    G <- rbind(c(-p[1] * th[1], 0), c(-p[2] * th[2], -p[2] * th[2]))     # d p / d (g0, g1)
    gd <- G[2, ] - G[1, ]; se <- if (is.null(V)) NA else sqrt(max(drop(t(gd) %*% V[b$cure - 1, b$cure - 1] %*% gd), 0))
    data.frame(latency = d, rho = r, loglik = -best$value, p0_obs = p[1], p0_ifn = p[2], diff = p[2] - p[1], se = se,
               lo = p[2] - p[1] - z975 * se, hi = p[2] - p[1] + z975 * se) })) }
rhos <- c(-0.99, -0.9, -0.75, -0.5, -0.25, 0, 0.5, 1, 2, 5, 10, 30, 100, 1000, 10000)
C1 <- do.call(rbind, lapply(dists, prof_rho, rhos = rhos))
C1$lr_vs_max <- 2 * (ave(C1$loglik, C1$latency, FUN = max) - C1$loglik)
write.csv(C1, file.path(OUT, "e1684_rho_profile.csv"), row.names = FALSE); cat("(c) done\n")
print(C1[, c("latency", "rho", "lr_vs_max", "diff", "lo", "hi")], digits = 3)

## ---------------- (g) expected against observed information at the Poisson fits ----------------
## I = sum over patterns of n_x * int_0^1 a a' K(G_x^{-1}(u)) th_x exp(-th_x u) du, a = d log h_pop / d par at rho = 0
## (package parameterization: log(1 + rho), cure coefficients, log sigma, [Q], latency coefficients);
## K: reverse Kaplan-Meier survivor of the censoring times, Pr(C >= t).
Kfun <- function(time, status) { km <- survfit(Surv(time, 1 - status) ~ 1)
  function(t) { s <- stepfun(km$time, c(1, km$surv)); out <- s(t - 1e-10); out[t > max(time)] <- 0; out } }
expected_info <- function(d) { f0 <- FIT[[d]]$poisson; par <- c(0, f0$par); K <- Kfun(e$time, e$status)
  gg <- d == "gengamma"; b <- .blocks(ncol(f0$Xc), ncol(f0$Xl), FALSE, gg)
  key <- apply(cbind(f0$Xc, f0$Xl), 1, paste, collapse = ","); pats <- which(!duplicated(key)); nx <- table(key)[key[pats]]
  gl <- statmod_free_gl <- function(m) { x <- cos(pi * (seq_len(m) - 0.25) / (m + 0.5))   # Gauss-Legendre nodes on (0,1)
    for (it in 1:100) { p0 <- 1; p1 <- x; for (k in 2:m) { p2 <- ((2 * k - 1) * x * p1 - (k - 1) * p0) / k; p0 <- p1; p1 <- p2 }
      dp <- m * (x * p1 - p0) / (x^2 - 1); x <- x - p1 / dp }
    list(x = (x + 1) / 2, w = 2 / ((1 - x^2) * dp^2) / 2) }
  q <- gl(400); I <- matrix(0, length(par), length(par))
  for (i in seq_along(pats)) { xc <- f0$Xc[pats[i], , drop = FALSE]; xl <- f0$Xl[pats[i], , drop = FALSE]
    th <- exp(sum(xc * par[b$cure])); s <- exp(par[b$lsig]); Lq <- .lat(d, if (gg) par[b$Q])
    tt <- exp(sum(xl * par[b$lat]) + s * Lq$q(q$x))
    lh <- function(pp) .lhS(pp, tt, xc[rep(1, length(tt)), , drop = FALSE], xl[rep(1, length(tt)), , drop = FALSE], d, FALSE)$lh
    A <- vapply(seq_along(par), function(j) { h <- 1e-6 * (1 + abs(par[j])); e1 <- replace(numeric(length(par)), j, h)
      (lh(par + e1) - lh(par - e1)) / (2 * h) }, numeric(length(tt)))
    wgt <- q$w * K(tt) * th * exp(-th * q$x)
    I <- I + nx[[i]] * crossprod(A * sqrt(wgt)) }
  Ieff <- I[1, 1] - drop(I[1, -1] %*% solve(I[-1, -1], I[-1, 1]))
  sc <- tryCatch(latentcure:::.score_stat(f0), error = function(e) list(R = NA, I_eff = NA))
  data.frame(latency = d, R_expected = Ieff / I[1, 1], Ieff_expected = Ieff, R_obs_poisson = sc$R, Ieff_obs_poisson = sc$I_eff,
             R_obs_dispersed = tryCatch(efficient_fraction(FIT[[d]]$nb), error = function(e) NA)) }
G1 <- do.call(rbind, lapply(dists, expected_info))
write.csv(G1, file.path(OUT, "expected_vs_observed_info.csv"), row.names = FALSE); cat("(g) done\n"); print(G1, digits = 4)

## ---------------- (i) accrual, dropout and alternative endpoints ----------------
info_K <- function(p0, dist, Kz, with_rho = FALSE) { Ld <- .lat(dist); th <- -log(p0)
  aa <- function(z) { ps <- Ld$psi(z); A <- rbind(1 / th, ps, z * ps - 1); if (with_rho) A <- rbind(-(2 * Ld$F(z) - 1) / 2, A); A }
  dens <- function(z) th * exp(-th * Ld$F(z)) * exp(Ld$lf(z)) * Kz(z); k <- if (with_rho) 4 else 3; I <- matrix(0, k, k)
  for (i in 1:k) for (j in i:k) I[i, j] <- I[j, i] <- integrate(function(z) { A <- aa(z); A[i, ] * A[j, ] * dens(z) },
    Ld$zlim[1], Ld$zlim[2], subdivisions = 2000L, rel.tol = 1e-9, stop.on.error = FALSE)$value
  I }
V_K <- function(p0, dist, Kz, law = "poisson") { I <- info_K(p0, dist, Kz, law == "nb"); j <- if (law == "nb") 2 else 1; p0^2 * solve(I)[j, j] }
Kacc <- function(a, f, lam) function(z) { t <- exp(SIGMA * z); exp(-lam * t) * if (a > 0) pmin(pmax((a + f - t) / a, 0), 1) else as.numeric(t <= f) }
I1 <- do.call(rbind, lapply(c(0.2, 0.4), function(p) do.call(rbind, lapply(c(0.8, 0.9), function(uf) {
  f <- exp(SIGMA * L$q(uf)); do.call(rbind, lapply(c(0, 0.5, 1, 2), function(am) do.call(rbind, lapply(c(0, 0.05, 0.1), function(lam) {
    Kz <- Kacc(am * f, f, lam); V <- 2 * V_K(p, "weibull", Kz) + 2 * V_K(p + 0.10, "weibull", Kz)
    data.frame(p00 = p, u_min = uf, accrual = am * f, followup_min = f, duration = am * f + f, dropout = lam,
               n = ceiling((z975 + qnorm(0.8))^2 * V / 0.10^2)) })))) }))))
write.csv(I1, file.path(OUT, "design_accrual_dropout.csv"), row.names = FALSE); cat("(i) accrual done\n")
## E1684-like design: control arm from the Poisson lognormal fit, treatment raises the cure fraction by 0.10
## (same latency); censoring as observed in E1684 (reverse Kaplan-Meier). Variances per patient of the
## Kaplan-Meier S(5) and RMST(9) from the asymptotic Greenwood forms with the model survival.
f <- FIT$lognormal$poisson; b <- .blocks(ncol(f$Xc), ncol(f$Xl), TRUE, FALSE); Ln <- .lat("lognormal")
g0 <- f$par[b$cure][1]; mu0 <- f$par[b$lat][1]; s0 <- exp(f$par[b$lsig]); p00 <- exp(-exp(g0)); p01 <- p00 + 0.10
K <- Kfun(e$time, e$status)
Sm <- function(t, p) exp(log(p) * Ln$F((log(t) - mu0) / s0)); hm <- function(t, p) -log(p) * exp(Ln$lf((log(t) - mu0) / s0)) / (s0 * t)
vS <- function(t, p) Sm(t, p)^2 * integrate(function(x) hm(x, p) / (Sm(x, p) * pmax(K(x), 1e-12)), 1e-8, t, subdivisions = 2000L)$value
vR <- function(tau, p) integrate(Vectorize(function(x) integrate(function(y) Sm(y, p), x, tau)$value^2 * hm(x, p) /
                                             (Sm(x, p) * pmax(K(x), 1e-12))), 1e-8, tau, subdivisions = 500L)$value
rmst <- function(tau, p) integrate(function(y) Sm(y, p), 0, tau)$value
zz <- (z975 + qnorm(0.8))^2
Kz_e <- function(z) K(exp(mu0 + s0 * z))
Vc <- 2 * V_K(p00, "lognormal", Kz_e) + 2 * V_K(p01, "lognormal", Kz_e)
E1 <- data.frame(endpoint = c("cure fraction", "survival at 5 years", "RMST to 9 years"),
                 control = c(p00, Sm(5, p00), rmst(9, p00)), treatment = c(p01, Sm(5, p01), rmst(9, p01)))
E1$difference <- E1$treatment - E1$control
E1$n <- ceiling(zz * c(Vc, 2 * vS(5, p00) + 2 * vS(5, p01), 2 * vR(9, p00) + 2 * vR(9, p01)) / E1$difference^2)
write.csv(E1, file.path(OUT, "e1684_endpoints.csv"), row.names = FALSE); cat("(i) endpoints done\n"); print(E1, digits = 4)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_local7.txt"))
