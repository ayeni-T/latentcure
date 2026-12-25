## Negative log-likelihood of a fitted model's data at a full parameter vector.
.nll_fit <- function(par, fit, poisson = fit$law == "poisson")
  .nll(par, fit$time, fit$status, fit$Xc, fit$Xl, fit$dist, poisson,
       if (is.null(fit$bounds)) c(-9, 12) else fit$bounds)

## Efficient score statistic for rho = 0 at a Poisson fit (observed information).
.score_stat <- function(f0, h = 1e-4) {
  if (f0$law != "poisson") stop("score_test needs the Poisson (null) fit")
  p1 <- c(0, f0$par)
  f <- function(r) .nll_fit(replace(p1, 1, r), f0, poisson = FALSE)
  U <- -(8 * (f(h) - f(-h)) - (f(2 * h) - f(-2 * h))) / (12 * h)          # score for log(1 + rho) = rho at 0
  H <- optimHess(p1, .nll_fit, fit = f0, poisson = FALSE)
  Hn <- H[-1, -1, drop = FALSE]
  Ieff <- H[1, 1] - drop(H[1, -1] %*% solve(Hn, H[-1, 1]))
  list(U = U, I = H[1, 1], I_eff = Ieff, R = Ieff / H[1, 1],
       stat = if (Ieff > 0) U^2 / Ieff else NA_real_, z = if (Ieff > 0) U / sqrt(Ieff) else NA_real_)
}

#' Efficient-score test of the Poisson latent-cause law
#'
#' Score test of \eqn{\rho=0} computed from the Poisson fit alone: the score for \eqn{\rho} at the
#' Poisson maximum-likelihood estimate (a Wilcoxon-type martingale score) divided by its efficient
#' observed information, \eqn{S=U_\rho^2/\hat I^*_\rho}, referred to \eqn{\chi^2_1}. The statistic is
#' asymptotically equivalent to the likelihood-ratio statistic of \code{\link{law_test}} but needs no fit of
#' the dispersed model. The reference distribution requires \eqn{\hat I^*_\rho>0}; when the efficient
#' information is zero or numerically negative (for example log-logistic latency) the function returns
#' \code{NA} with a warning. That case should be reported as inconclusive, not as a non-rejection: in the
#' simulations of the accompanying paper it occurred in 6--14\% of samples at \eqn{n=50}, in 34--42\% with
#' incomplete follow-up and in 44--47\% under log-logistic latency, and the reported rejection rates of the
#' test are conditional on its being defined.
#' @inheritParams fit_cure
#' @param quiet suppress the printed summary.
#' @return list: score \code{U}, information \code{I}, efficient information \code{I_eff}, efficient fraction
#'   \code{R}, statistic, signed \code{z} (positive values point to over-dispersion), p-value and the fit.
#' @examples
#' set.seed(1); d <- rcure(200, p0 = 0.3)
#' score_test(survival::Surv(time, status) ~ 1, data = d, starts = 2)
#' @export
score_test <- function(formula, latency = ~1, data, dist = "weibull", starts = 8, quiet = FALSE) {
  f0 <- fit_cure(formula, latency, data, dist, "poisson", starts)
  s <- .score_stat(f0)
  if (!is.finite(s$stat)) warning("efficient information for rho is not positive: the chi-square reference does not apply")
  out <- c(s, list(p.value = if (is.finite(s$stat)) pchisq(s$stat, 1, lower.tail = FALSE) else NA_real_, fit = f0))
  if (!quiet) cat(sprintf("Score test (%s latency): S = %.3f, z = %.3f, p = %.4g, efficient fraction = %.4f\n",
                          dist, out$stat, out$z, out$p.value, out$R))
  invisible(out)
}

#' Profile-likelihood interval for a difference in cure fractions
#'
#' Interval for \eqn{\Delta=p_0(x_2)-p_0(x_1)} from the profile likelihood
#' \eqn{\ell_p(\Delta)=\max\{\ell(\psi):p_0(x_2)-p_0(x_1)=\Delta\}}, as
#' \eqn{\{\Delta: 2[\hat\ell-\ell_p(\Delta)]\le\chi^2_{1,1-\alpha}\}}. Unlike the Wald interval of
#' \code{\link{cure_contrast}}, it is invariant to the parametrization and can be asymmetric when the cure
#' fractions are weakly determined. The two patterns must differ in a cure covariate that is zero in one of
#' them (for example a treatment indicator). All other parameters, including shared latency and dispersion
#' parameters, are profiled out.
#' @param fit \code{latentcure} object.
#' @param newdata data frame with two rows: reference pattern first.
#' @param level confidence level.
#' @param maxit maximum number of outward steps (of one Wald standard error) when bracketing each limit.
#' @details A warning is given if a constrained fit attains a higher log-likelihood than \code{fit}, which
#'   means that \code{fit} is not the global maximum or that the likelihood is numerically unstable.
#' @return list: \code{interval} (estimate, Wald and profile limits; a limit is \code{NA} if it lies beyond
#'   the feasible range or was not bracketed) and \code{profile} (evaluated points).
#' @export
profile_contrast <- function(fit, newdata, level = 0.95, maxit = 30) {
  if (nrow(newdata) != 2) stop("newdata must have two rows (reference first)")
  X <- .Xcure(fit, newdata)
  b <- .blocks(ncol(fit$Xc), ncol(fit$Xl), fit$law == "poisson", fit$dist == "gengamma")
  g <- fit$par[b$cure]
  k <- which(X[1, ] == 0 & X[2, ] != 0)[1]; solve_row <- 2L
  if (is.na(k)) { k <- which(X[2, ] == 0 & X[1, ] != 0)[1]; solve_row <- 1L }
  if (is.na(k)) stop("the two patterns must differ in a cure covariate that is zero in one of them")
  other <- 3L - solve_row; jk <- b$cure[k]
  full <- function(free, D) {
    par <- numeric(length(fit$par)); par[-jk] <- free
    gg <- par[b$cure]; p_o <- exp(-exp(sum(X[other, ] * gg)))
    p_s <- if (solve_row == 2L) p_o + D else p_o - D
    if (!(p_s > 0 && p_s < 1)) return(NULL)
    par[jk] <- (log(-log(p_s)) - sum(X[solve_row, -k] * gg[-k])) / X[solve_row, k]
    par
  }
  obj <- function(free, D) { p <- full(free, D); if (is.null(p)) 1e10 else .nll_fit(p, fit) }
  cc <- cure_contrast(fit, newdata, level)$contrast
  D0 <- cc$estimate[1]; se <- cc$se[1]; crit <- qchisq(level, 1); lmax <- fit$loglik
  warm <- fit$par[-jk]; pts <- data.frame(delta = numeric(0), lr = numeric(0))
  prof <- function(D) {
    o <- optim(warm, obj, D = D, method = "BFGS", control = list(maxit = 5000, reltol = 1e-12))
    o2 <- optim(fit$par[-jk], obj, D = D, method = "BFGS", control = list(maxit = 5000, reltol = 1e-12))
    if (o2$value < o$value) o <- o2
    if (o$value < 1e9) warm <<- o$par
    lr <- if (o$value >= 1e9) Inf else 2 * (lmax + o$value)
    pts[nrow(pts) + 1, ] <<- c(D, lr); lr - crit
  }
  limit <- function(sgn) {
    warm <<- fit$par[-jk]; a <- D0; fa <- -crit
    for (i in seq_len(maxit)) {
      bpt <- D0 + sgn * i * se; fb <- prof(bpt)
      if (!is.finite(fb)) return(NA_real_)
      if (fb > 0) return(stats::uniroot(prof, sort(c(a, bpt)), f.lower = if (sgn > 0) fa else fb,
                                        f.upper = if (sgn > 0) fb else fa, tol = 1e-6)$root)
      a <- bpt; fa <- fb
    }
    NA_real_
  }
  lo <- limit(-1); hi <- limit(1)
  if (any(pts$lr < -0.01, na.rm = TRUE))
    warning("the constrained fit exceeded the unconstrained maximum: the fit is not the global maximum or the ",
            "likelihood is numerically unstable; refit from other starting values before using the interval")
  list(interval = data.frame(estimate = D0, se = se, wald_lower = cc$lower[1], wald_upper = cc$upper[1],
                             profile_lower = lo, profile_upper = hi, level = level),
       profile = pts[order(pts$delta), ])
}
