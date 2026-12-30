## Asymptotic quantities for the simulation tables (latentcure 0.4.2): IF and SD of the Poisson and dispersed
## fits for each S and X cell, asymptotic power for S2, local power for L, asymptotic SD of the contrast for D.
suppressMessages(library(latentcure)); stopifnot(as.character(packageVersion("latentcure")) == "0.4.2")
S <- read.csv("sum6/summary_S.csv")
S$IF_P <- NA; S$IF_D <- NA; S$sdc_P <- NA; S$sdc_D <- NA; S$power_asym <- NA
for (i in seq_len(nrow(S))) { k <- S[i, ]; if (k$true_lat == k$fit_lat) {
  S$sdc_P[i] <- followup_inflation(k$p0, k$u_tau, k$fit_lat, "poisson")$sd_coef
  S$IF_P[i] <- followup_inflation(k$p0, k$u_tau, k$fit_lat, "poisson")$IF
  S$sdc_D[i] <- followup_inflation(k$p0, k$u_tau, k$fit_lat, "nb")$sd_coef
  S$IF_D[i] <- followup_inflation(k$p0, k$u_tau, k$fit_lat, "nb")$IF
  if (k$rho != 0 && k$fit_lat == "weibull") S$power_asym[i] <- law_test_power(k$rho, k$n, k$p0, k$u_tau, "weibull")$power } }
write.csv(S, "sum6/summary_S.csv", row.names = FALSE)
X <- read.csv("sum6/summary_X.csv")
X$IF_P <- mapply(function(sc, p0, u, fl) if (sc %in% c("high_cure", "loglogistic", "binomial_count", "random_cens"))
  followup_inflation(p0, u, fl)$IF else NA, X$scenario, X$p0, X$u_tau, X$fit_lat)
write.csv(X, "sum6/summary_X.csv", row.names = FALSE)
L <- read.csv("sum6/summary_L.csv")
L$power_local <- mapply(function(rho, n, p0) pnorm(rho * sqrt(n * law_test_power(1, 1, p0, 1)$I_eff) - qnorm(0.975)), L$rho, L$n, L$p0)
write.csv(L, "sum6/summary_L.csv", row.names = FALSE)
D <- read.csv("sum6/summary_D.csv")
D$sd_asym <- mapply(function(a, d, pw, u, l, n) { V <- cure_n(c(a, a + ifelse(d == 0, 0.10, d)), u_tau = u, power = pw, law = l)$V
  sqrt(sum(V / c(0.5, 0.5)) / n) }, D$p00, D$delta, D$power, D$u_tau, D$law, D$n)
write.csv(D, "sum6/summary_D.csv", row.names = FALSE)
cat("theory extras written\n")
print(subset(S, study == "S1" & rho == 0 & n == 1000 & p0 == 0.5)[, c("u_tau", "IF_emp", "IF_P", "IF_D")])
