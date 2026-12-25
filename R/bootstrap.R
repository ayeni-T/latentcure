## Draw event times from a fitted Poisson cure model for the rows of its design.
.rpop <- function(fit) {
  b <- .blocks(ncol(fit$Xc), ncol(fit$Xl), TRUE, fit$dist == "gengamma")
  L <- .lat(fit$dist, fit$Q); th <- exp(drop(fit$Xc %*% fit$par[b$cure]))
  mu <- drop(fit$Xl %*% fit$par[b$lat]); s <- exp(fit$par[b$lsig])
  G <- -log(stats::runif(length(th))) / th; t <- rep(Inf, length(th)); sus <- G < 1
  t[sus] <- exp(mu[sus] + s * L$q(G[sus])); t
}

## Draw censoring times from the reverse Kaplan-Meier estimate (mass beyond the last censoring time
## is placed at the largest observed time).
.rcens_km <- function(time, status) {
  km <- survival::survfit(survival::Surv(time, 1 - status) ~ 1)
  Fc <- 1 - km$surv; u <- stats::runif(length(time))
  j <- findInterval(u, c(0, Fc), left.open = TRUE)
  out <- km$time[pmin(j, length(km$time))]; out[u > max(Fc)] <- max(time); out
}

#' Parametric-bootstrap test of the Poisson latent-cause law
#'
#' Calibrates the likelihood-ratio statistic for \eqn{\rho=0} by simulating from the fitted Poisson cure
#' model. Censoring is either a known administrative time \code{tau} (one value or one per subject) or drawn
#' from the reverse Kaplan-Meier estimate. The p-value is \eqn{(1+\#\{LRT^*_b\ge LRT\})/(B+1)}; choose
#' \code{B} with \eqn{\alpha(B+1)} an integer (e.g. 499, 999, 1999).
#' @inheritParams fit_cure
#' @param B number of bootstrap samples.
#' @param cens \code{"km"} (reverse Kaplan-Meier) or \code{"fixed"} (use \code{tau}).
#' @param tau administrative censoring time(s) for \code{cens = "fixed"}.
#' @param starts optimiser starts for each bootstrap fit (warm-started at the fitted values).
#' @param quiet suppress the printed summary.
#' @param bounds numerical range of \eqn{\log(1+\rho)} (see \code{\link{fit_cure}}).
#' @param diagnostics if \code{TRUE}, also return per-sample diagnostics: events, \eqn{\hat\rho},
#'   whether \eqn{\hat\rho} reached the bound and the efficient score statistic.
#' @return list: observed LRT, asymptotic and bootstrap p-values, bootstrap statistics, number used
#'   (and \code{diag}, a data frame, when \code{diagnostics = TRUE}).
#' @export
law_test_bootstrap <- function(formula, latency = ~1, data, dist = "weibull", B = 499, cens = c("km", "fixed"),
                               tau = NULL, starts = 2, quiet = FALSE, bounds = c(-9, 12), diagnostics = FALSE) {
  cens <- match.arg(cens)
  lt <- law_test(formula, latency, data, dist, starts = max(starts, 4), quiet = TRUE, bounds = bounds)
  f0 <- lt$poisson; i0 <- f0$par; i1 <- lt$nb$par
  vars <- unique(c(all.vars(delete.response(terms(formula))), all.vars(latency)))
  stat <- rep(NA_real_, B)
  dg <- if (diagnostics) data.frame(events = rep(NA_integer_, B), rho = NA_real_, at_bound = NA, score = NA_real_) else NULL
  for (b in seq_len(B)) {
    tt <- .rpop(f0)
    cc <- if (cens == "fixed") { if (is.null(tau)) stop("tau needed for cens = 'fixed'"); rep_len(tau, length(tt)) } else
      .rcens_km(f0$time, f0$status)
    db <- data.frame(data[, vars, drop = FALSE], .time = pmin(tt, cc), .status = as.integer(tt <= cc))
    fb <- stats::update(formula, survival::Surv(.time, .status) ~ .)
    stat[b] <- tryCatch({
      g0 <- fit_cure(fb, latency, db, dist, "poisson", starts, init = i0)
      g1 <- fit_cure(fb, latency, db, dist, "nb", starts, init = i1, bounds = bounds)
      if (diagnostics) { dg$events[b] <- sum(db$.status); dg$rho[b] <- g1$rho; dg$at_bound[b] <- g1$rho_at_bound
        dg$score[b] <- tryCatch(.score_stat(g0)$stat, error = function(e) NA_real_) }
      max(2 * (g1$loglik - g0$loglik), 0) }, error = function(e) NA_real_)
  }
  ok <- is.finite(stat)
  out <- list(LRT = lt$LRT, p.asymptotic = lt$p.value,
              p.bootstrap = (1 + sum(stat[ok] >= lt$LRT)) / (sum(ok) + 1), B = sum(ok), stat = stat, fit = lt,
              diag = dg)
  if (!quiet) cat(sprintf("Bootstrap law test (%s latency): LRT = %.3f, asymptotic p = %.4g, bootstrap p = %.4g (B = %d)\n",
                          dist, out$LRT, out$p.asymptotic, out$p.bootstrap, out$B))
  invisible(out)
}
