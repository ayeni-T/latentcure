#' latentcure: identifiability diagnostics and design for latent-cause cure models
#'
#' Population survival \eqn{S(t)=\{1+\rho G(t)\}^{-v/\rho}}, \eqn{v=\theta_0\rho/\log(1+\rho)},
#' cure fraction \eqn{p_0=e^{-\theta_0}}; \eqn{\rho=0} is the promotion-time (Poisson) model.
#' The score for \eqn{\rho} at \eqn{\rho=0} is the Wilcoxon martingale \eqn{-\frac12\int\{2G(t)-1\}dM(t)},
#' the same for every near-Poisson latent-cause law.
#'
#' @examples
#' \donttest{
#' data(nwtco, package = "survival")
#' nw <- data.frame(time = nwtco$edrel / 365.25, status = nwtco$rel,
#'                  unfav = as.integer(nwtco$histol == 2), stage = factor(nwtco$stage))
#' lt <- law_test(survival::Surv(time, status) ~ unfav + stage, latency = ~ unfav + stage,
#'                data = nw, dist = "lognormal", starts = 3)
#' lt$cure
#' followup_check(lt$poisson)
#' followup_inflation(0.4, c(0.8, 0.9, 0.95, 1))
#' cure_n(c(0.20, 0.30), u_tau = 0.9)
#' }
#' @keywords internal
#' @importFrom survival Surv
#' @importFrom stats optim optimHess model.matrix model.frame model.response pnorm qnorm dnorm pgamma qgamma update pchisq qchisq
#'   plogis qlogis dlogis pchisq integrate rnorm median coef vcov logLik setNames delete.response terms
#' @importFrom utils head
"_PACKAGE"
