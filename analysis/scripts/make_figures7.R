## Figure 5 (calendar follow-up and sample size, E1684 latencies), from local7/design_calendar.csv (local7.R, item a).
## Same style as make_figures6.R: base R, 7.2 in wide, 400 dpi, smallest text 7 pt.
## Usage: Rscript make_figures7.R <local7 dir> <out dir>
a <- commandArgs(TRUE); L7 <- a[1]; OUT <- a[2]; dir.create(OUT, FALSE, TRUE)
B <- "#1b4f8a"; O <- "#c0612b"; G <- "#4b8b3b"; GR <- "#9a9a9a"; DK <- "#4d4d4d"
cal <- read.csv(file.path(L7, "design_calendar.csv"))
fc <- c(weibull = B, lognormal = O, loglogistic = G, gengamma = DK); fl <- c(weibull = 1, lognormal = 2, loglogistic = 4, gengamma = 5)
fp <- c(weibull = 16, lognormal = 15, loglogistic = 17, gengamma = 1)
fn <- c(weibull = "Weibull", lognormal = "lognormal", loglogistic = "log-logistic", gengamma = "generalized gamma")
print(cal[cal$years %in% c(5, 10, 15), c("latency", "years", "u_tau", "n_delta10")])
# Changed: panel letter b placed at the panel corner, clear of its title.
# Shows: fig5_calendar.png: E1684 planning: line plots, calendar follow-up (years) across; (a) latency reached u_tau, (b) total n for a 0.10 gain, four latencies. At 5 years n is 760 (Weibull), 989 (lognormal), 845 (log-logistic), 1660 (generalized gamma); at 15 years 622-936.
# Methods: fig5_calendar.png
# 1. Fit the four Poisson-law latency models (Weibull, lognormal, log-logistic, generalized gamma) to E1684 with treatment in both parts (latentcure 0.4.2, law_test).
# 2. For the observation arm of each fit, compute the latency probability reached, u_tau = G(tau), at calendar follow-up of 3, 5, 7, 10, 15, 20 and 30 years.
# 3. Compute the total sample size from formula (24) to raise the control cure fraction by 0.10, 1:1 allocation, 5% two-sided level, 80% power, administrative censoring at tau.
# 4. Plot u_tau and n against follow-up; n on a log scale.
png(file.path(OUT, "fig5_calendar.png"), width = 7.2, height = 2.9, units = "in", res = 400, pointsize = 9,
    type = if (capabilities("cairo")) "cairo" else "Xlib")
par(mfrow = c(1, 2), mar = c(3.2, 3.6, 2, 0.9), mgp = c(2, 0.5, 0), tcl = -0.3, las = 1, bty = "l", cex.axis = 7 / 9, cex = 1, font.main = 1)
plot(NA, xlim = c(3, 30), ylim = c(0.55, 1), xlab = "Calendar follow-up (years)", ylab = expression("Latency reached, " * u[tau]))
abline(h = 1, col = GR, lwd = 0.6)
for (d in names(fc)) { x <- cal[cal$latency == d, ]; lines(x$years, x$u_tau, col = fc[d], lty = fl[d], lwd = 1.5); points(x$years, x$u_tau, col = fc[d], pch = fp[d], cex = 0.7) }
legend("bottomright", legend = fn, col = fc, lty = fl, pch = fp, lwd = 1.5, bty = "n", cex = 7 / 9)
title(main = "Effective follow-up, observation arm", adj = 0, line = 0.6)
text(grconvertX(0.012, "nfc", "user"), grconvertY(0.975, "nfc", "user"), "a", xpd = NA, font = 2, cex = 10 / 9, adj = c(0, 1))
plot(NA, xlim = c(3, 30), ylim = c(550, 2600), log = "y", xlab = "Calendar follow-up (years)", ylab = "Total sample size", yaxt = "n")
axis(2, at = c(600, 800, 1000, 1500, 2000, 2500))
for (d in names(fc)) { x <- cal[cal$latency == d, ]; lines(x$years, x$n_delta10, col = fc[d], lty = fl[d], lwd = 1.5); points(x$years, x$n_delta10, col = fc[d], pch = fp[d], cex = 0.7) }
title(main = expression("Sample size for " * Delta * " = 0.10, 80% power"), adj = 0, line = 0.6)
text(grconvertX(0.012, "nfc", "user"), grconvertY(0.975, "nfc", "user"), "b", xpd = NA, font = 2, cex = 10 / 9, adj = c(0, 1))
graphics.off()
