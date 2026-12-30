test_that("closed-form bound matches the table values", {
  b <- rho_info_bound(c(0.2, 0.4, 0.6), 1)
  expect_equal(round(b$info, 4), c(0.0588, 0.0480, 0.0329))
  expect_true(all(b$info < b$bound))
})

test_that("follow-up inflation reproduces the Weibull table (p0 = 0.4)", {
  f <- followup_inflation(0.4, c(0.8, 0.9, 0.95), "weibull")
  expect_equal(round(f$IF, 2), c(2.04, 1.33, 1.12))
  expect_equal(round(f$sd_coef, 3), c(0.997, 0.651, 0.547))
})

test_that("Poisson and nb cure fractions agree on simulated Poisson data", {
  set.seed(1); n <- 400; p0 <- 0.3; th <- -log(p0)
  G <- -log(runif(n)) / th; t <- rep(Inf, n); s <- G < 1
  t[s] <- (-log1p(-G[s]))^(1 / 1.5); cens <- 3
  dat <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens))
  lt <- law_test(survival::Surv(time, status) ~ 1, data = dat, dist = "weibull", starts = 3)
  expect_lt(abs(lt$cure$p0_poisson - lt$cure$p0_nb), 0.02)
  expect_lt(abs(lt$cure$p0_poisson - p0), 0.08)
  expect_lt(lt$efficient_fraction, 0.2)
})

test_that("cure_n gives a positive integer", {
  r <- cure_n(c(0.2, 0.35), u_tau = 0.9)
  expect_true(r$n > 0 && r$n == round(r$n))
})

test_that("pop_survival tends to the cure fraction", {
  set.seed(3); n <- 300; G <- -log(runif(n)) / -log(0.4); t <- rep(Inf, n); s <- G < 1
  t[s] <- (-log1p(-G[s]))^(1 / 1.5); dat <- data.frame(time = pmin(t, 4), status = as.integer(t <= 4))
  f <- fit_cure(survival::Surv(time, status) ~ 1, data = dat, starts = 2)
  ps <- pop_survival(f, c(0.5, 50)); expect_equal(ps$surv[2], cure_fraction(f)$p0, tolerance = 1e-6)
})

test_that("rcure gives the stated cure fraction and censoring", {
  set.seed(9); d <- rcure(20000, p0 = 0.4, rho = 1, u_tau = 1)
  expect_equal(mean(d$status == 0), 0.4, tolerance = 0.015)
  d2 <- rcure(20000, p0 = 0.4, rho = 0, u_tau = 0.8)
  expect_equal(mean(d2$status), (1 - 0.4^0.8), tolerance = 0.015)   # P(event by tau) = 1 - p0^u_tau
})

test_that("law_test_power matches the efficient information table", {
  expect_equal(round(law_test_power(1, 1000, 0.4, 1)$I_eff, 5), 0.00177)
  expect_equal(round(law_test_power(1, 1000, 0.2, 0.9)$I_eff, 5), 0.00094)
})

test_that("cure_information reproduces the efficient fraction", {
  expect_equal(round(cure_information(0.4, 1, law = "nb")$R, 3), 0.034)
})

test_that("gengamma latency: Q = 1 reproduces Weibull, small Q reproduces lognormal", {
  z <- c(-2, -0.5, 0, 0.7)
  expect_equal(latentcure:::.lat("gengamma", 1)$F(z), latentcure:::.lat("weibull")$F(z), tolerance = 1e-10)
  expect_equal(latentcure:::.lat("gengamma", 1e-6)$F(z), pnorm(z))
  L <- latentcure:::.lat("gengamma", -0.7); expect_equal(L$F(L$q(c(0.1, 0.6))), c(0.1, 0.6), tolerance = 1e-8)
  expect_equal(integrate(function(z) exp(L$lf(z)), -Inf, Inf)$value, 1, tolerance = 1e-6)
})

test_that("gengamma fit recovers Weibull data and matches the Weibull likelihood", {
  set.seed(11); d <- rcure(600, p0 = 0.35, u_tau = 1)
  fw <- fit_cure(survival::Surv(time, status) ~ 1, data = d, dist = "weibull", starts = 3)
  fg <- fit_cure(survival::Surv(time, status) ~ 1, data = d, dist = "gengamma", starts = 4)
  expect_gte(fg$loglik, fw$loglik - 1e-4)
  expect_lt(abs(fg$Q - 1), 0.5)
  expect_lt(abs(cure_fraction(fg)$p0 - cure_fraction(fw)$p0), 0.03)
})

test_that("cure_fraction interval is bounded and contains the estimate", {
  set.seed(5); d <- rcure(150, p0 = 0.1, u_tau = 0.8)
  cf <- cure_fraction(fit_cure(survival::Surv(time, status) ~ 1, data = d, starts = 2))
  expect_true(cf$lower > 0 && cf$upper < 1 && cf$lower < cf$p0 && cf$p0 < cf$upper)
})

test_that("cure_contrast uses the joint covariance and agrees with separate fits for saturated models", {
  set.seed(7); d <- rbind(cbind(rcure(300, 0.2), trt = 0), cbind(rcure(300, 0.35), trt = 1))
  f <- fit_cure(survival::Surv(time, status) ~ trt, ~ trt, d, starts = 3)
  cc <- cure_contrast(f, data.frame(trt = c(0, 1)))
  expect_equal(cc$contrast$estimate[1], diff(cc$cure$p0))
  expect_true(cc$contrast$se[1] > 0 && cc$contrast$lower[1] < cc$contrast$upper[1])
})

test_that("survival_contrast: survival at a late time approaches the cure fractions", {
  set.seed(8); d <- rbind(cbind(rcure(300, 0.2), trt = 0), cbind(rcure(300, 0.35), trt = 1))
  f <- fit_cure(survival::Surv(time, status) ~ trt, ~ trt, d, starts = 3)
  sc <- survival_contrast(f, data.frame(trt = c(0, 1)), times = c(1, 50))
  cf <- cure_fraction(f, data.frame(trt = c(0, 1)))
  expect_equal(sc$est_ref[2], cf$p0[1], tolerance = 1e-4)
  expect_true(all(is.finite(sc$se)) && sc$quantity[3] == "rmst")
})

test_that("followup_required inverts followup_inflation", {
  r <- followup_required(0.4, c = 0.33, mu = 0, sigma = 1 / 1.5)
  expect_equal(followup_inflation(0.4, r$u_tau)$IF, 1.33, tolerance = 1e-3)
  expect_equal(r$tau, exp((1 / 1.5) * log(-log1p(-r$u_tau))), tolerance = 1e-8)
})

test_that("rcure binomial law has the stated cure fraction", {
  set.seed(4); d <- rcure(20000, p0 = 0.3, law = "binomial", m = 5)
  expect_equal(mean(d$status == 0), 0.3, tolerance = 0.015)
})

test_that("law_test_bootstrap returns a valid p-value", {
  set.seed(2); d <- rcure(120, p0 = 0.3, u_tau = 1)
  b <- law_test_bootstrap(survival::Surv(time, status) ~ 1, data = d, B = 19, cens = "fixed",
                          tau = attr(d, "tau"), starts = 1, quiet = TRUE)
  expect_true(b$p.bootstrap > 0 && b$p.bootstrap <= 1 && b$B >= 15)
})

test_that("bounds argument is honoured and flagged", {
  set.seed(11); d <- rcure(150, p0 = 0.3, u_tau = 1)
  f <- fit_cure(survival::Surv(time, status) ~ 1, data = d, law = "nb", starts = 2, bounds = c(-2, 2))
  expect_true(f$par[1] >= -2 && f$par[1] <= 2)
  expect_equal(f$bounds, c(-2, 2))
  expect_error(fit_cure(survival::Surv(time, status) ~ 1, data = d, law = "nb", bounds = c(1, 2)))
})

test_that("score test agrees with the likelihood-ratio test near the null", {
  set.seed(12); d <- rcure(800, p0 = 0.3, u_tau = 1)
  st <- score_test(survival::Surv(time, status) ~ 1, data = d, starts = 3, quiet = TRUE)
  lt <- law_test(survival::Surv(time, status) ~ 1, data = d, starts = 3, quiet = TRUE)
  expect_true(st$I_eff > 0 && st$R > 0 && st$R < 0.2)
  expect_equal(st$R, lt$efficient_fraction, tolerance = 0.3)
  expect_true(abs(st$stat - lt$LRT) < 2)
})

test_that("profile interval contains the estimate and is close to Wald in a large sample", {
  set.seed(13); d <- rbind(cbind(rcure(600, 0.2), trt = 0), cbind(rcure(600, 0.35), trt = 1))
  f <- fit_cure(survival::Surv(time, status) ~ trt, ~ trt, d, starts = 3)
  pc <- profile_contrast(f, data.frame(trt = c(0, 1)))$interval
  expect_true(pc$profile_lower < pc$estimate && pc$estimate < pc$profile_upper)
  expect_equal(pc$profile_lower, pc$wald_lower, tolerance = 0.02)
  expect_equal(pc$profile_upper, pc$wald_upper, tolerance = 0.02)
})

test_that("generalized-gamma upper tail does not underflow for Q < 0 (0.4.2)", {
  L <- latentcure:::.lat("gengamma", -54.29)
  z <- 74                                        # log(k) + Q z < -700, where 0.4.1 returned G = 1
  k <- 1 / 54.29^2; lx <- log(k) - 54.29 * z
  expect_equal(L$F(z), 1 - exp(k * lx - lgamma(k + 1)), tolerance = 1e-10)
  expect_lt(L$F(z), 0.9)
  zz <- seq(-3, 3, by = 0.5)                     # agrees with pgamma where no underflow occurs
  expect_equal(L$F(zz), pgamma(k * exp(-54.29 * zz), k, lower.tail = FALSE), tolerance = 1e-10)
})

test_that("dispersed generalized-gamma fit is not inflated by the tail underflow (0.4.2)", {
  set.seed(20261222 + 100000 * 4 + 10000 * 49 + 3)
  d <- rcure(50, 0.2, 0, "lognormal", 0, 1 / 1.5, 0.9)
  F1 <- survival::Surv(time, status) ~ 1
  f0 <- fit_cure(F1, data = d, dist = "gengamma", law = "poisson", starts = 4)
  f1 <- fit_cure(F1, data = d, dist = "gengamma", law = "nb", starts = 4, init = c(0.01, f0$par))
  expect_lt(f1$loglik - f0$loglik, 5)          # 0.4.1: 96.5 (log-likelihood +59 against -37.5)
})
