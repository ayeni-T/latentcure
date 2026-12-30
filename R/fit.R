## Latency families on the log scale: log T = mu + sigma Z.
## gengamma: Prentice (1974) generalized gamma with shape Q (Q = 1 Weibull, Q -> 0 lognormal).
.lat <- function(dist, Q = NULL) switch(dist,
  weibull     = list(F = function(z) -expm1(-exp(z)), lf = function(z) z - exp(z),
                     lF = function(z) { ez <- exp(z); o <- log(-expm1(-ez)); i <- z < -30; o[i] <- z[i] - ez[i] / 2; o },
                     q = function(u) log(-log1p(-u)), psi = function(z) exp(z) - 1, zlim = c(-40, 4)),
  lognormal   = list(F = pnorm, lf = function(z) dnorm(z, log = TRUE), lF = function(z) pnorm(z, log.p = TRUE),
                     q = qnorm, psi = function(z) z, zlim = c(-12, 12)),
  loglogistic = list(F = plogis, lf = function(z) dlogis(z, log = TRUE), lF = function(z) plogis(z, log.p = TRUE),
                     q = qlogis, psi = function(z) 2 * plogis(z) - 1, zlim = c(-40, 40)),
  gengamma    = {
    if (is.null(Q) || !is.finite(Q)) stop("gengamma needs a finite shape Q")
    if (abs(Q) < 1e-4) .lat("lognormal") else {
      k <- 1 / Q^2
      qz <- function(u) if (Q > 0) log(qgamma(u, k) / k) / Q else log(qgamma(1 - u, k) / k) / Q
      # x = k exp(Qz) underflows to 0 when lx = log(k) + Qz < -700; the gamma tail is then evaluated from
      # P(X <= x) = x^k / Gamma(k + 1) on the log scale.  For Q < 0 the upper tail is needed, and without this
      # branch G was returned as exactly 1 (fixed in 0.4.2).
      lFz <- function(z) { lx <- log(k) + Q * z; i <- lx < -700
        if (Q > 0) { o <- pgamma(exp(lx), k, log.p = TRUE); o[i] <- k * lx[i] - lgamma(k + 1); o }
        else { o <- pgamma(exp(lx), k, lower.tail = FALSE, log.p = TRUE); o[i] <- log1p(-exp(k * lx[i] - lgamma(k + 1))); o } }
      Fz <- function(z) exp(lFz(z))
      list(F = Fz, lF = lFz, lf = function(z) log(abs(Q)) + k * log(k) + k * (Q * z - exp(Q * z)) - lgamma(k),
           q = qz, psi = function(z) (exp(Q * z) - 1) / Q, zlim = c(qz(1e-12), qz(1 - 1e-12)))
    }
  },
  stop("dist must be 'weibull', 'lognormal', 'loglogistic' or 'gengamma'"))

## Indices of the parameter blocks.  par = (r [nb], gamma (cure), log sigma, Q [gengamma], beta (latency)).
.blocks <- function(pc, pl, poisson, gg) {
  o <- if (poisson) 0 else 1
  list(r = if (poisson) integer(0) else 1, cure = o + seq_len(pc), lsig = o + pc + 1,
       Q = if (gg) o + pc + 2 else integer(0), lat = o + pc + 1 + gg + seq_len(pl))
}

## Log hazard and log survival of the population model at the data.
.lhS <- function(par, t, Xc, Xl, dist, poisson) {
  gg <- dist == "gengamma"; b <- .blocks(ncol(Xc), ncol(Xl), poisson, gg)
  rho <- if (poisson) 0 else expm1(par[b$r])
  th0 <- exp(drop(Xc %*% par[b$cure])); s <- exp(par[b$lsig])
  L <- .lat(dist, if (gg) par[b$Q])
  mu <- drop(Xl %*% par[b$lat]); z <- (log(t) - mu) / s
  lG <- L$lF(z); G <- exp(lG); lg <- L$lf(z) - log(s) - log(t)
  # theta0 * G is formed on the log scale: G can underflow to 0 where theta0 is very large, which would
  # otherwise remove the survival term from the likelihood and let it grow without limit.
  if (abs(rho) < 1e-8) list(lh = log(th0) + lg, lS = -exp(log(th0) + lG)) else {
    v <- th0 * rho / log1p(rho); x <- rho * G
    lS <- ifelse(abs(x) < 1e-10, -exp(log(v) + lG), -(v / rho) * log1p(x))
    list(lh = log(v) + lg - log1p(x), lS = lS) }
}

## Negative log-likelihood.  Population survival S = {1 + rho G}^(-v / rho), v = theta0 rho / log(1 + rho),
## rho = exp(r) - 1; rho -> 0 gives the Poisson (promotion-time) model S = exp(-theta0 G).
.nll <- function(par, t, d, Xc, Xl, dist, poisson, bounds = c(-9, 12)) {
  if (!poisson && (par[1] < bounds[1] || par[1] > bounds[2])) return(1e10)   # numerical range of log(1 + rho)
  val <- tryCatch({ o <- .lhS(par, t, Xc, Xl, dist, poisson); -sum(d * o$lh + o$lS) }, error = function(e) Inf)
  if (is.finite(val)) val else 1e10
}

#' Fit a latent-cause cure model
#'
#' @param formula \code{Surv(time, status) ~ x}: covariates of the cure fraction,
#'   \eqn{p_0(x) = \exp\{-\exp(x^\top\gamma)\}}.
#' @param latency one-sided formula for the latency location (default \code{~1}).
#' @param data data frame.
#' @param dist latency distribution: \code{"weibull"}, \code{"lognormal"}, \code{"loglogistic"} or
#'   \code{"gengamma"} (generalized gamma, shape \eqn{Q} estimated).
#' @param law \code{"poisson"} (promotion time) or \code{"nb"} (working dispersed model: negative-binomial
#'   latent count for \eqn{\rho>0}; for \eqn{-1<\rho<0} a continuous extension of the survival model, which is
#'   a binomial latent count only when \eqn{-\vartheta/\rho} is an integer).
#' @param starts number of optimiser starts.
#' @param init optional starting values (first start).
#' @param bounds numerical range of \eqn{\log(1+\rho)} for \code{law = "nb"} (default \eqn{[-9, 12]}, that is
#'   \eqn{-0.99988 < \rho < 1.6\times10^5}). The bound only prevents the optimiser from following a
#'   likelihood that keeps increasing towards a degenerate limit; it does not change interior maxima.
#' @return object of class \code{latentcure}; \code{rho_at_bound} flags a dispersed fit whose
#'   \eqn{\log(1+\rho)} ended within 0.1 of \code{bounds} (no interior maximum).
#' @export
fit_cure <- function(formula, latency = ~1, data, dist = "weibull", law = c("poisson", "nb"), starts = 8,
                     init = NULL, bounds = c(-9, 12)) {
  if (length(bounds) != 2 || !(bounds[1] < 0 && bounds[2] > 0)) stop("bounds must be c(lower < 0, upper > 0)")
  law <- match.arg(law); .lat(dist, if (dist == "gengamma") 1)
  mf <- model.frame(formula, data); y <- model.response(mf)
  t <- y[, 1]; d <- y[, 2]
  if (any(t <= 0)) stop("survival times must be positive")
  Xc <- model.matrix(formula, data); Xl <- model.matrix(latency, data)
  poisson <- law == "poisson"; gg <- dist == "gengamma"
  st <- c(if (!poisson) 0.01, log(-log(max(min(mean(d == 0), 0.95), 0.05))), rep(0, ncol(Xc) - 1),
          0, if (gg) 0.5, log(stats::median(t[d == 1])), rep(0, ncol(Xl) - 1))
  if (!is.null(init)) { if (length(init) != length(st)) stop("init has the wrong length"); st <- init }
  best <- NULL
  for (k in seq_len(starts)) {
    s0 <- st + if (k > 1) rnorm(length(st), 0, 0.3) else 0
    o <- try(optim(s0, .nll, t = t, d = d, Xc = Xc, Xl = Xl, dist = dist, poisson = poisson, bounds = bounds,
                   method = "BFGS", control = list(maxit = 5000, reltol = 1e-12)), silent = TRUE)
    if (!inherits(o, "try-error") && (is.null(best) || o$value < best$value)) best <- o
  }
  if (is.null(best)) stop("optimisation failed")
  H <- optimHess(best$par, .nll, t = t, d = d, Xc = Xc, Xl = Xl, dist = dist, poisson = poisson, bounds = bounds)
  nm <- c(if (!poisson) "log(1+rho)", paste0("cure:", colnames(Xc)), "log(sigma)", if (gg) "Q",
          paste0("lat:", colnames(Xl)))
  names(best$par) <- nm; dimnames(H) <- list(nm, nm)
  V <- tryCatch(solve(H), error = function(e) matrix(NA, length(nm), length(nm), dimnames = list(nm, nm)))
  structure(list(par = best$par, vcov = V, hessian = H, loglik = -best$value, convergence = best$convergence,
                 n = length(t), events = sum(d), dist = dist, law = law, formula = formula, latency = latency,
                 Xc = Xc, Xl = Xl, time = t, status = d, Q = if (gg) unname(best$par["Q"]) else NULL,
                 rho = if (poisson) 0 else unname(expm1(best$par[1])),
                 rho_at_bound = !poisson && (best$par[1] < bounds[1] + 0.1 || best$par[1] > bounds[2] - 0.1),
                 bounds = bounds), class = "latentcure")
}

#' @method coef latentcure
#' @param object,x \code{latentcure} object.
#' @param ... unused.
#' @rdname fit_cure
#' @export
coef.latentcure <- function(object, ...) object$par
#' @rdname fit_cure
#' @export
vcov.latentcure <- function(object, ...) object$vcov
#' @rdname fit_cure
#' @export
logLik.latentcure <- function(object, ...) structure(object$loglik, df = length(object$par), class = "logLik")
#' @rdname fit_cure
#' @export
print.latentcure <- function(x, ...) {
  cat(sprintf("Latent-cause cure model: law = %s, latency = %s\nn = %d, events = %d, logLik = %.3f, AIC = %.2f\n",
              x$law, x$dist, x$n, x$events, x$loglik, -2 * x$loglik + 2 * length(x$par)))
  se <- sqrt(pmax(diag(x$vcov), 0))
  print(round(cbind(estimate = x$par, se = se), 4))
  if (x$law == "nb") cat(sprintf("rho = %.4f; efficient fraction of rho = %.4f\n", x$rho, efficient_fraction(x)))
  invisible(x)
}

## Design rows of the cure part (distinct fitted rows or newdata).
.Xcure <- function(fit, newdata) if (is.null(newdata)) unique(fit$Xc) else
  model.matrix(delete.response(terms(fit$formula)), newdata)

#' Cure fraction with delta-method standard error and bounded confidence interval
#'
#' The interval is computed on the complementary log-log scale, \eqn{\eta = x^\top\gamma},
#' \eqn{p_0 = \exp(-e^\eta)}, so it stays inside (0, 1).
#' @param fit \code{latentcure} object.
#' @param newdata data frame of cure covariates (default: distinct rows of the fitted design).
#' @param level confidence level.
#' @export
cure_fraction <- function(fit, newdata = NULL, level = 0.95) {
  X <- .Xcure(fit, newdata); z <- qnorm(1 - (1 - level) / 2)
  idx <- grep("^cure:", names(fit$par)); g <- fit$par[idx]; V <- fit$vcov[idx, idx, drop = FALSE]
  out <- t(apply(X, 1, function(x) { eta <- sum(x * g); th <- exp(eta); p <- exp(-th); gr <- -p * th * x
    se_eta <- sqrt(max(drop(t(x) %*% V %*% x), 0))
    c(p0 = p, se = sqrt(max(drop(t(gr) %*% V %*% gr), 0)),
      lower = exp(-exp(eta + z * se_eta)), upper = exp(-exp(eta - z * se_eta))) }))
  data.frame(X[, -1, drop = FALSE], out, row.names = NULL, check.names = FALSE)
}

#' Efficient fraction of the dispersion parameter
#'
#' \eqn{\hat R_\rho = 1/\{\hat I_{\rho\rho}[\hat I^{-1}]_{\rho\rho}\}}; standard-error inflation is \eqn{\hat R_\rho^{-1/2}}.
#' @param fit \code{latentcure} object with \code{law = "nb"}.
#' @export
efficient_fraction <- function(fit) {
  if (fit$law != "nb") stop("efficient_fraction needs law = 'nb'")
  unname(1 / (fit$hessian[1, 1] * fit$vcov[1, 1]))
}

#' Likelihood-ratio test of the Poisson latent-cause law (rho = 0)
#'
#' Tests \eqn{\rho=0} within the working model, where 0 is interior (\eqn{\rho>-1}), against \eqn{\chi^2_1}.
#' The \eqn{\chi^2_1} reference requires positive efficient information for \eqn{\rho}; it is not justified
#' when the information is singular (for example log-logistic latency, where the test is conservative), and
#' in the simulations of the accompanying paper it was oversized in small samples with complete follow-up
#' and highly sensitive to latency misspecification. See \code{\link{law_test_bootstrap}} for a
#' parametric-bootstrap calibration and \code{\link{score_test}} for the efficient-score test.
#' @inheritParams fit_cure
#' @param quiet suppress the printed summary.
#' @return list with both fits, LRT, p-value, rho, efficient fraction and SE inflation.
#' @export
law_test <- function(formula, latency = ~1, data, dist = "weibull", starts = 8, quiet = FALSE, bounds = c(-9, 12)) {
  f0 <- fit_cure(formula, latency, data, dist, "poisson", starts)
  i0 <- append(f0$par, 0.01, after = 0)
  f1 <- fit_cure(formula, latency, data, dist, "nb", starts, init = i0, bounds = bounds)
  lrt <- max(2 * (f1$loglik - f0$loglik), 0); R <- efficient_fraction(f1)
  c0 <- cure_fraction(f0); c1 <- cure_fraction(f1); k <- ncol(c0) - 4
  cure <- data.frame(c0[, seq_len(k), drop = FALSE], p0_poisson = c0$p0, se_poisson = c0$se,
                     p0_nb = c1$p0, se_nb = c1$se, check.names = FALSE)
  out <- list(poisson = f0, nb = f1, LRT = lrt, p.value = pchisq(lrt, 1, lower.tail = FALSE),
              rho = f1$rho, rho_at_bound = f1$rho_at_bound, efficient_fraction = R, se_inflation = 1 / sqrt(R),
              cure = cure)
  if (!quiet) cat(sprintf("Law test (%s latency): LRT = %.3f, p = %.4g, rho = %.4g, efficient fraction = %.4f, SE inflation = %.1f\n",
                          dist, lrt, out$p.value, out$rho, R, 1 / sqrt(R)))
  invisible(out)
}

## Population survival at `times` for one covariate row, as a function of the parameter vector.
.spop <- function(par, fit, xc, xl, times) {
  b <- .blocks(ncol(fit$Xc), ncol(fit$Xl), fit$law == "poisson", fit$dist == "gengamma")
  rho <- if (fit$law == "poisson") 0 else expm1(par[b$r])
  L <- .lat(fit$dist, if (fit$dist == "gengamma") par[b$Q])
  th <- exp(sum(xc * par[b$cure])); mu <- sum(xl * par[b$lat]); s <- exp(par[b$lsig])
  G <- L$F((log(times) - mu) / s)
  if (abs(rho) < 1e-8) exp(-th * G) else { v <- th * rho / log1p(rho); (1 + rho * G)^(-v / rho) }
}

## Design rows (cure, latency) of the fit or of newdata.
.Xboth <- function(fit, newdata) {
  if (is.null(newdata)) { X <- cbind(fit$Xc, fit$Xl); keep <- !duplicated(apply(X, 1, paste, collapse = "\r"))
    list(Xc = fit$Xc[keep, , drop = FALSE], Xl = fit$Xl[keep, , drop = FALSE]) } else
    list(Xc = model.matrix(delete.response(terms(fit$formula)), newdata), Xl = model.matrix(fit$latency, newdata))
}

#' Fitted population survival curves
#'
#' \eqn{S_{\rm pop}(t\mid x)} for each distinct covariate pattern of the fit (or \code{newdata}).
#' @param fit \code{latentcure} object.
#' @param times vector of times.
#' @param newdata optional data frame with the cure and latency covariates.
#' @return long data frame: pattern, time, survival.
#' @export
pop_survival <- function(fit, times, newdata = NULL) {
  X <- .Xboth(fit, newdata)
  do.call(rbind, lapply(seq_len(nrow(X$Xc)), function(i) {
    data.frame(pattern = i, X$Xc[rep(i, length(times)), -1, drop = FALSE], time = times,
               surv = .spop(fit$par, fit, X$Xc[i, ], X$Xl[i, ], times), row.names = NULL, check.names = FALSE)
  }))
}
