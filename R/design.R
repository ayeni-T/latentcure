## Information of (theta0, mu, sigma[, rho]) under the Poisson cure model, latency on the z-scale,
## administrative censoring at z_tau (Theorem 5 of the methodology). Free of the latency location and scale.
.info <- function(p0, z_tau, dist, with_rho = FALSE, Q = NULL) {
  L <- .lat(dist, Q); th <- -log(p0); hi <- min(z_tau, L$zlim[2])
  a <- function(z) { ps <- L$psi(z)
    A <- rbind(1 / th, ps, z * ps - 1); if (with_rho) A <- rbind(-(2 * L$F(z) - 1) / 2, A); A }
  dens <- function(z) th * exp(-th * L$F(z)) * exp(L$lf(z))
  k <- if (with_rho) 4 else 3; I <- matrix(0, k, k)
  for (i in 1:k) for (j in i:k) I[i, j] <- I[j, i] <- integrate(function(z) {
    A <- a(z); A[i, ] * A[j, ] * dens(z) }, L$zlim[1], hi, subdivisions = 2000L, rel.tol = 1e-10)$value
  I
}
.Vp0 <- function(p0, u_tau, dist, law = "poisson", Q = NULL) {
  L <- .lat(dist, Q); z <- if (u_tau >= 1) Inf else L$q(u_tau)
  if (law == "poisson") p0^2 * solve(.info(p0, z, dist, FALSE, Q))[1, 1] else p0^2 * solve(.info(p0, z, dist, TRUE, Q))[2, 2]
}

#' Follow-up inflation factor for the cure fraction
#'
#' \eqn{\mathrm{IF}(u_\tau) = \{V(p_0,u_\tau)/V(p_0,1)\}^{1/2}}, where \eqn{u_\tau = G(\tau)} is the share of the
#' latency distribution reached by the end of follow-up (administrative censoring).
#' @param p0 cure fraction.
#' @param u_tau latency probability reached by the end of follow-up (vector allowed).
#' @param dist latency distribution.
#' @param law \code{"poisson"} or \code{"nb"} (dispersion also estimated).
#' @param Q generalized-gamma shape (treated as known) for \code{dist = "gengamma"}.
#' @return data frame with \code{sd_coef}, the asymptotic standard-deviation coefficient of the cure-fraction
#'   estimator (its standard error is approximately \code{sd_coef} divided by \eqn{\sqrt{n}}), and the inflation
#'   factor \code{IF}.
#' @export
followup_inflation <- function(p0, u_tau, dist = "weibull", law = "poisson", Q = NULL) {
  full <- .Vp0(p0, 1, dist, law, Q)
  v <- vapply(u_tau, function(u) .Vp0(p0, u, dist, law, Q), numeric(1))
  data.frame(p0 = p0, u_tau = u_tau, sd_coef = sqrt(v), IF = sqrt(v / full))
}

#' Follow-up check for a fitted model
#'
#' For each distinct covariate pattern: fitted cure fraction, latency probability reached by the
#' largest follow-up time in that pattern, and the follow-up inflation factor.
#' @param fit \code{latentcure} object.
#' @param tau optional common end of follow-up (default: largest observed time per pattern).
#' @export
followup_check <- function(fit, tau = NULL) {
  L <- .lat(fit$dist, fit$Q); X <- cbind(fit$Xc, fit$Xl); key <- apply(X, 1, paste, collapse = "\r")
  first <- !duplicated(key); s <- exp(fit$par["log(sigma)"])
  ic <- grep("^cure:", names(fit$par)); il <- grep("^lat:", names(fit$par))
  out <- lapply(which(first), function(i) {
    rows <- key == key[i]; th <- exp(sum(fit$Xc[i, ] * fit$par[ic])); p0 <- exp(-th)
    mu <- sum(fit$Xl[i, ] * fit$par[il]); tt <- if (is.null(tau)) max(fit$time[rows]) else tau
    u <- L$F((log(tt) - mu) / s)
    data.frame(n = sum(rows), events = sum(fit$status[rows]), tau = tt, p0 = p0, u_tau = u,
               IF = followup_inflation(p0, min(u, 1), fit$dist, Q = fit$Q)$IF)
  })
  cbind(fit$Xc[first, -1, drop = FALSE], do.call(rbind, out), row.names = NULL)
}

#' Two-arm sample size for a difference in cure fractions
#'
#' First-order (normal-approximation) formula
#' \eqn{n = (z_{1-\alpha/2}+z_{1-\beta})^2 \Delta^{-2} \sum_j V(p_{0j},u_{\tau j})/\pi_j}.
#' @param p0 length-2 vector of cure fractions (control, treatment).
#' @param u_tau latency probability reached by the end of follow-up (scalar or length 2).
#' @param alpha two-sided level.
#' @param power target power.
#' @param alloc allocation to the treatment arm.
#' @param dist latency distribution.
#' @param law \code{"poisson"} or \code{"nb"}.
#' @param Q generalized-gamma shape (treated as known) for \code{dist = "gengamma"}.
#' @details The formula assumes that the two arms are fitted separately, so that their cure-fraction
#'   estimators are independent. When the arms are fitted jointly with shared latency or dispersion
#'   parameters, the variance of the difference is \eqn{\nabla\Delta^\top I^{-1}\nabla\Delta}, which
#'   can be smaller; \code{\link{cure_contrast}} gives it for a fitted model. In the simulations of the
#'   accompanying paper the formula gave close to the target power under the Poisson law with complete
#'   effective follow-up, was moderately optimistic with incomplete follow-up (power 0.73--0.78 for a target
#'   of 0.80), and with the dispersion estimated and incomplete follow-up gave a conservative test with a
#'   substantial power shortfall. Check a planned design by simulation (\code{\link{rcure}}) before use.
#' @return total sample size (rounded up), with the per-arm variances.
#' @export
cure_n <- function(p0, u_tau = 1, alpha = 0.05, power = 0.8, alloc = 0.5, dist = "weibull", law = "poisson", Q = NULL) {
  u_tau <- rep_len(u_tau, 2); pi <- c(1 - alloc, alloc)
  V <- c(.Vp0(p0[1], u_tau[1], dist, law, Q), .Vp0(p0[2], u_tau[2], dist, law, Q))
  n <- (qnorm(1 - alpha / 2) + qnorm(power))^2 / diff(p0)^2 * sum(V / pi)
  list(n = ceiling(n), n_per_arm = ceiling(n * pi), V = V)
}

#' Closed-form bound on the information about the latent-cause law
#'
#' With the latency known and administrative censoring at \eqn{u_\tau}:
#' \eqn{I^*_{\rho|\theta_0} = (1-p_0^{u_\tau})u_\tau^2\{x^{-2} - 1/(4\sinh^2(x/2))\} < (1-p_0)/12}, \eqn{x=-u_\tau\log p_0}.
#' @param p0 cure fraction.
#' @param u_tau latency probability reached.
#' @export
rho_info_bound <- function(p0, u_tau = 1) {
  x <- -log(p0) * u_tau
  data.frame(p0 = p0, u_tau = u_tau,
             info = (1 - p0^u_tau) * u_tau^2 * (1 / x^2 - 1 / (4 * sinh(x / 2)^2)),
             bound = (1 - p0^u_tau) * u_tau^2 / 12)
}

#' Power of the test of the Poisson latent-cause law
#'
#' Asymptotic power of the level-\eqn{\alpha} test of \eqn{\rho=0} at a local alternative \eqn{\rho},
#' \eqn{\Phi(|\rho|\sqrt{n I^*_\rho}-z_{1-\alpha/2})}, and the sample size for a target power,
#' \eqn{n_\rho=(z_{1-\alpha/2}+z_{1-\beta})^2/(\rho^2 I^*_\rho)} (Proposition 5). \eqn{I^*_\rho} is the
#' efficient information per patient (latency, cure fraction and scale estimated), administrative censoring at \eqn{u_\tau}.
#' @param rho alternative dispersion.
#' @param n sample size (for the power).
#' @param p0 cure fraction.
#' @param u_tau latency probability reached by the end of follow-up.
#' @param dist latency distribution.
#' @param alpha two-sided level.
#' @param power target power (for the sample size).
#' @details This is a first-order local approximation. Because \eqn{I^*_\rho} is small, the alternatives
#'   that give a nominal power are far from \eqn{\rho=0}, and in simulation the empirical power stayed well
#'   below the target even at \eqn{n=5000} (0.32--0.35 for a target of 0.5, 0.49--0.55 for 0.8). Use it to
#'   describe the information required, not as a sample-size calculator.
#' @return list with the efficient information, the power at \code{n} and the sample size for \code{power}.
#' @examples
#' law_test_power(rho = 1, n = 1000, p0 = 0.3)
#' @export
law_test_power <- function(rho, n, p0, u_tau = 1, dist = "weibull", alpha = 0.05, power = 0.8) {
  L <- .lat(dist); z <- if (u_tau >= 1) Inf else L$q(u_tau)
  I <- 1 / solve(.info(p0, z, dist, TRUE))[1, 1]
  list(I_eff = I, power = stats::pnorm(abs(rho) * sqrt(n * I) - qnorm(1 - alpha / 2)),
       n_required = ceiling((qnorm(1 - alpha / 2) + qnorm(power))^2 / (rho^2 * I)))
}

#' Fisher information of the cure model per patient
#'
#' Information matrix of Theorem 5 under administrative censoring at \eqn{u_\tau}, for the parameters
#' \eqn{(\rho, \theta_0, \mu, \sigma)} (\code{law = "nb"}) or \eqn{(\theta_0, \mu, \sigma)} (\code{law = "poisson"}),
#' evaluated at \eqn{\rho = 0}; free of the latency location and scale.
#' @param p0 cure fraction.
#' @param u_tau latency probability reached by the end of follow-up.
#' @param dist latency distribution.
#' @param law \code{"poisson"} or \code{"nb"}.
#' @return list with the information matrix \code{I} and, for \code{law = "nb"}, the efficient
#'   information \code{I_eff} and efficient fraction \code{R} of \eqn{\rho}.
#' @examples
#' cure_information(0.4, 0.9, law = "nb")$R
#' @export
cure_information <- function(p0, u_tau = 1, dist = "weibull", law = c("poisson", "nb")) {
  law <- match.arg(law); L <- .lat(dist); z <- if (u_tau >= 1) Inf else L$q(u_tau)
  I <- .info(p0, z, dist, law == "nb")
  nm <- c(if (law == "nb") "rho", "theta0", "mu", "sigma"); dimnames(I) <- list(nm, nm)
  if (law == "poisson") return(list(I = I))
  Ieff <- 1 / solve(I)[1, 1]
  list(I = I, I_eff = Ieff, R = Ieff / I[1, 1])
}

#' Follow-up needed for a target precision of the cure fraction
#'
#' Smallest latency probability \eqn{u^*_\tau} with \eqn{\mathrm{IF}(u^*_\tau)\le 1+c}, and the corresponding
#' calendar time \eqn{\tau^* = \exp\{\mu+\sigma G_0^{-1}(u^*_\tau)\}} for latency \eqn{\log T=\mu+\sigma Z}.
#' Supply either \code{p0}, \code{mu}, \code{sigma} directly, or a fitted model (and optionally \code{newdata}).
#' @param p0 cure fraction(s).
#' @param c tolerated relative increase of the standard error (e.g. 0.1 = 10\%).
#' @param dist latency distribution.
#' @param law \code{"poisson"} or \code{"nb"}.
#' @param mu,sigma latency location and scale on the log-time scale.
#' @param Q generalized-gamma shape.
#' @param fit optional \code{latentcure} object (takes \code{p0}, \code{mu}, \code{sigma}, \code{dist} from it).
#' @param newdata optional covariate rows for \code{fit}.
#' @details The calendar time depends on how the latency is extrapolated beyond the data. A very long
#'   \eqn{\tau^*} under a plausible latency indicates that the precision target cannot be reached by longer
#'   follow-up, and that a finite-time estimand (survival at a fixed time or restricted mean survival time)
#'   may be the more appropriate target.
#' @return data frame: p0, c, u_tau, tau.
#' @examples
#' followup_required(0.4, c = c(0.1, 0.25), mu = 0, sigma = 1 / 1.5)
#' @export
followup_required <- function(p0 = NULL, c = 0.1, dist = "weibull", law = "poisson", mu = 0, sigma = 1,
                              Q = NULL, fit = NULL, newdata = NULL) {
  if (!is.null(fit)) {
    X <- .Xboth(fit, newdata); b <- .blocks(ncol(fit$Xc), ncol(fit$Xl), fit$law == "poisson", fit$dist == "gengamma")
    p0 <- exp(-exp(drop(X$Xc %*% fit$par[b$cure]))); mu <- drop(X$Xl %*% fit$par[b$lat])
    sigma <- exp(fit$par[b$lsig]); dist <- fit$dist; Q <- fit$Q
  }
  L <- .lat(dist, Q); mu <- rep_len(mu, length(p0))
  do.call(rbind, lapply(seq_along(p0), function(i) do.call(rbind, lapply(c, function(cc) {
    f <- function(u) followup_inflation(p0[i], u, dist, law, Q)$IF - (1 + cc)
    u <- if (f(0.5) <= 0) 0.5 else stats::uniroot(f, c(0.5, 0.99999), tol = 1e-6)$root
    data.frame(p0 = p0[i], c = cc, u_tau = u, tau = exp(mu[i] + unname(sigma) * L$q(u)))
  }))))
}
