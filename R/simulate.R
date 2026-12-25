#' Simulate data from a latent-cause cure model
#'
#' Draws by inversion from the working model \eqn{S_{\rm pop}(t)=\{1+\rho G(t)\}^{-v/\rho}},
#' \eqn{v=\theta_0\rho/\log(1+\rho)}, \eqn{\theta_0=-\log p_0} (\eqn{\rho=0}: Poisson,
#' \eqn{S_{\rm pop}=e^{-\theta_0G}}), or from a genuine binomial latent count
#' \eqn{N\sim{\rm Bin}(m,q)}, \eqn{S_{\rm pop}=(1-qG)^m}, \eqn{q=1-p_0^{1/m}}, with log-location-scale latency
#' \eqn{\log T=\mu+\sigma Z}.
#' @param n sample size.
#' @param p0 cure fraction.
#' @param rho dispersion of the working model (\eqn{\rho>-1}); ignored for \code{law = "binomial"}.
#' @param dist latency distribution: \code{"weibull"}, \code{"lognormal"}, \code{"loglogistic"} or \code{"gengamma"}.
#' @param mu,sigma latency location and scale on the log-time scale.
#' @param u_tau latency probability reached by the end of follow-up: administrative censoring at
#'   \eqn{\tau=G^{-1}(u_\tau)}; \code{u_tau = 1} follows every patient to 1.5 times the last event.
#' @param law \code{"working"} or \code{"binomial"}.
#' @param m number of binomial trials for \code{law = "binomial"}.
#' @param cens \code{"admin"} (censoring at \eqn{\tau} only) or \code{"uniform"} (additional independent
#'   censoring \eqn{C\sim U(0,2\tau)}, then administrative censoring at \eqn{\tau}).
#' @param Q generalized-gamma shape.
#' @return data frame with \code{time}, \code{status} and the censoring time as attribute \code{tau}.
#' @examples
#' d <- rcure(200, p0 = 0.3, rho = 0, u_tau = 0.9)
#' mean(d$status)
#' @export
rcure <- function(n, p0, rho = 0, dist = "weibull", mu = 0, sigma = 1 / 1.5, u_tau = 1,
                  law = c("working", "binomial"), m = 5, cens = c("admin", "uniform"), Q = NULL) {
  law <- match.arg(law); cens <- match.arg(cens)
  L <- .lat(dist, Q); V <- stats::runif(n)
  if (law == "binomial") {
    q <- 1 - p0^(1 / m); G <- ifelse(V <= p0, Inf, (1 - V^(1 / m)) / q)
  } else {
    if (rho <= -1) stop("rho must exceed -1")
    th0 <- -log(p0)
    G <- if (abs(rho) < 1e-12) -log(V) / th0 else { v <- th0 * rho / log1p(rho); (V^(-rho / v) - 1) / rho }
  }
  t <- rep(Inf, n); sus <- G < 1                    # G >= 1 <=> cured
  t[sus] <- exp(mu + sigma * L$q(G[sus]))
  tau <- if (u_tau < 1) exp(mu + sigma * L$q(u_tau)) else max(c(t[is.finite(t)], 1)) * 1.5
  cc <- if (cens == "uniform") pmin(stats::runif(n, 0, 2 * tau), tau) else rep(tau, n)
  structure(data.frame(time = pmin(t, cc), status = as.integer(t <= cc)), tau = tau)
}
