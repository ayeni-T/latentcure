#' Contrast of cure fractions between two covariate patterns
#'
#' Difference \eqn{p_0(x_2)-p_0(x_1)} and ratio \eqn{p_0(x_2)/p_0(x_1)} with delta-method standard
#' errors that use the full covariance of the fitted cure parameters (the two patterns share parameters,
#' so their estimates are correlated). The difference interval is Wald; the ratio interval is Wald on
#' the log scale; the pattern-specific intervals are on the complementary log-log scale.
#' @param fit \code{latentcure} object.
#' @param newdata data frame with two rows: reference pattern first.
#' @param level confidence level.
#' @return list with the two cure fractions and a data frame of the difference and ratio.
#' @export
cure_contrast <- function(fit, newdata, level = 0.95) {
  if (nrow(newdata) != 2) stop("newdata must have two rows (reference first)")
  X <- .Xcure(fit, newdata); z <- qnorm(1 - (1 - level) / 2)
  idx <- grep("^cure:", names(fit$par)); g <- fit$par[idx]; V <- fit$vcov[idx, idx, drop = FALSE]
  th <- exp(drop(X %*% g)); p <- exp(-th); Gr <- -(p * th) * X           # rows: gradients of p1, p2
  gd <- Gr[2, ] - Gr[1, ]; se_d <- sqrt(max(drop(t(gd) %*% V %*% gd), 0))
  gl <- Gr[2, ] / p[2] - Gr[1, ] / p[1]; se_l <- sqrt(max(drop(t(gl) %*% V %*% gl), 0))
  d <- p[2] - p[1]; lr <- log(p[2] / p[1])
  list(cure = cure_fraction(fit, newdata, level),
       contrast = data.frame(measure = c("difference", "ratio"), estimate = c(d, exp(lr)),
                             se = c(se_d, exp(lr) * se_l),
                             lower = c(d - z * se_d, exp(lr - z * se_l)), upper = c(d + z * se_d, exp(lr + z * se_l)),
                             p.value = 2 * pnorm(-abs(c(d / se_d, lr / se_l)))))
}

## Central-difference gradient.
.grad <- function(f, x) {
  h <- 1e-5 * (1 + abs(x))
  vapply(seq_along(x), function(j) { e <- replace(numeric(length(x)), j, h[j]); (f(x + e) - f(x - e)) / (2 * h[j]) },
         numeric(length(f(x))))
}

#' Survival and restricted-mean contrasts within follow-up
#'
#' Population survival at fixed times and restricted mean survival time up to \code{tau} for two covariate
#' patterns, with their differences (pattern 2 minus pattern 1). Standard errors use the delta method with
#' numerical gradients and the full covariance of the fit. These contrasts do not extrapolate beyond
#' follow-up and complement the cure-fraction contrast.
#' @param fit \code{latentcure} object.
#' @param newdata data frame with two rows (reference first) holding the cure and latency covariates.
#' @param times times for the survival contrast.
#' @param tau truncation time for the restricted mean (default: largest of \code{times}).
#' @param level confidence level.
#' @return data frame: quantity, time, estimates for both patterns, difference, SE and interval.
#' @export
survival_contrast <- function(fit, newdata, times, tau = max(times), level = 0.95) {
  if (nrow(newdata) != 2) stop("newdata must have two rows (reference first)")
  X <- .Xboth(fit, newdata); z <- qnorm(1 - (1 - level) / 2)
  grid <- seq(0, tau, length.out = 2001)[-1]; w <- tau / 2000
  qfun <- function(par) {
    s1 <- .spop(par, fit, X$Xc[1, ], X$Xl[1, ], c(times, grid)); s2 <- .spop(par, fit, X$Xc[2, ], X$Xl[2, ], c(times, grid))
    k <- length(times); r1 <- w * (sum(s1[-(1:k)]) - s1[length(s1)] / 2 + 1 / 2)
    r2 <- w * (sum(s2[-(1:k)]) - s2[length(s2)] / 2 + 1 / 2)
    c(s1[1:k], r1, s2[1:k], r2)
  }
  est <- qfun(fit$par); J <- .grad(qfun, fit$par); m <- length(times) + 1
  D <- J[(m + 1):(2 * m), , drop = FALSE] - J[1:m, , drop = FALSE]
  se <- sqrt(pmax(rowSums((D %*% fit$vcov) * D), 0)); dif <- est[(m + 1):(2 * m)] - est[1:m]
  data.frame(quantity = c(rep("survival", length(times)), "rmst"), time = c(times, tau),
             est_ref = est[1:m], est_cmp = est[(m + 1):(2 * m)], difference = dif, se = se,
             lower = dif - z * se, upper = dif + z * se, p.value = 2 * pnorm(-abs(dif / se)))
}
