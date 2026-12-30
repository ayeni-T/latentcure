## Figures 1-4 for the co-author revision, from the round-6 results (latentcure 0.4.2).
## Base R graphics, 7.2 in wide (page width), 400 dpi, smallest text 7 pt.
## Usage: Rscript make_figures6.R <sum6 dir> <round6res dir> <out dir>
suppressPackageStartupMessages(library(latentcure)); stopifnot(as.character(packageVersion("latentcure")) == "0.4.2")
a <- commandArgs(TRUE); SUM <- a[1]; R6 <- a[2]; OUT <- a[3]; dir.create(OUT, FALSE, TRUE)
T6 <- file.path(R6, "tables6"); FD <- file.path(R6, "figdata6")
B <- "#1b4f8a"; O <- "#c0612b"; G <- "#4b8b3b"; GR <- "#9a9a9a"; TX <- "#6B6B6B"; DK <- "#4d4d4d"
open_png <- function(file, h) {
  png(file.path(OUT, file), width = 7.2, height = h, units = "in", res = 400, pointsize = 9,
      type = if (capabilities("cairo")) "cairo" else "Xlib")
  par(mgp = c(2, 0.5, 0), tcl = -0.3, las = 1, bty = "l", cex.axis = 7 / 9, cex.lab = 1, cex.main = 1, font.main = 1)
}
title_left <- function(txt) title(main = txt, adj = 0, line = 0.6)
letter <- function(l) text(grconvertX(0.012, "nfc", "user"), grconvertY(0.975, "nfc", "user"), l, xpd = NA, font = 2, cex = 10 / 9, adj = c(0, 1))
leg <- function(...) legend(..., bty = "n", cex = 7 / 9)
bars <- function(x, p, se, col) arrows(x, pmax(p - 1.96 * se, 0), x, pmin(p + 1.96 * se, 1), angle = 90, code = 3, length = 0.02, col = col, lwd = 0.8)
lab_end <- function(x, y, txt, col) text(x, y, txt, pos = 4, cex = 7 / 9, col = col, xpd = NA, offset = 0.25)

## ---------------- Figure 1: theory ----------------
us <- c(seq(0.70, 0.99, by = 0.01), 0.995, 0.999, 1)
IF <- function(p0, dist, law) { s <- followup_inflation(p0, us, dist, law)$sd_coef; s / followup_inflation(p0, 1, dist, law)$sd_coef }
th <- do.call(rbind, lapply(c(0.2, 0.4, 0.6), function(p0)
  data.frame(p0 = p0, u = us, IF_pois = IF(p0, "weibull", "poisson"), IF_disp = IF(p0, "weibull", "nb"),
             R_rho = sapply(us, function(u) cure_information(p0, u, "weibull", "nb")$R))))
fam <- do.call(rbind, lapply(c("weibull", "lognormal", "loglogistic"), function(d) data.frame(dist = d, u = us, IF = IF(0.4, d, "poisson"))))
write.csv(th, file.path(OUT, "fig1_values_weibull.csv"), row.names = FALSE); write.csv(fam, file.path(OUT, "fig1_values_families.csv"), row.names = FALSE)
print(fam[fam$u %in% c(0.7, 0.8, 0.9, 0.95), ])
cols <- c(B, O, G); pchs <- c(16, 15, 17); p0s <- c(0.2, 0.4, 0.6); mk <- us %in% us[seq(1, length(us), 6)]
open_png("fig1_theory.png", 2.8); par(mfrow = c(1, 3), mar = c(3.2, 3.4, 2, 2.6), cex = 1)
plot(NA, xlim = c(0.7, 1), ylim = c(0.95, 9), log = "y", xlab = expression("Latency reached, " * u[tau]),
     ylab = "SE inflation of cure fraction", yaxt = "n")
axis(2, at = c(1, 1.5, 2, 3, 5, 8), labels = c("1", "1.5", "2", "3", "5", "8")); abline(h = 1, col = GR, lwd = 0.6)
for (i in 1:3) { d <- th[th$p0 == p0s[i], ]
  lines(d$u, d$IF_pois, col = cols[i], lwd = 1.6); points(d$u[mk], d$IF_pois[mk], col = cols[i], pch = pchs[i], cex = 0.7)
  lines(d$u, d$IF_disp, col = cols[i], lwd = 1.1, lty = 2) }
text(0.80, 4.6, "dispersion\nestimated", cex = 7 / 9, adj = c(0, 0.5)); text(0.715, 2.2, "Poisson law", cex = 7 / 9, adj = c(0, 1))
leg("topright", legend = paste0("p0 = ", p0s), col = cols, pch = pchs, lwd = 1.6)
title_left("Weibull latency"); letter("a")
plot(NA, xlim = c(0.7, 1), ylim = c(0.95, 4), log = "y", xlab = expression("Latency reached, " * u[tau]), ylab = "", yaxt = "n")
axis(2, at = c(1, 1.5, 2, 3, 4)); abline(h = 1, col = GR, lwd = 0.6)
fc <- c(weibull = B, lognormal = O, loglogistic = G); fl <- c(weibull = 1, lognormal = 2, loglogistic = 4)
fn <- c(weibull = "Weibull", lognormal = "lognormal", loglogistic = "log-logistic")
for (d in names(fc)) { x <- fam[fam$dist == d, ]; lines(x$u, x$IF, col = fc[d], lwd = 1.6, lty = fl[d]) }
leg("topright", legend = fn, col = fc, lty = fl, lwd = 1.6)
title_left(expression("Latency family, " * p[0] == 0.4)); letter("b")
par(mar = c(3.2, 3.6, 2, 0.8))
plot(NA, xlim = c(0.7, 1), ylim = c(0, 0.04), xlab = expression("Latency reached, " * u[tau]),
     ylab = expression("Efficient fraction of " * rho * ", " * R[rho]))
for (i in 1:3) { d <- th[th$p0 == p0s[i], ]
  lines(d$u, d$R_rho, col = cols[i], lwd = 1.6); points(d$u[mk], d$R_rho[mk], col = cols[i], pch = pchs[i], cex = 0.7) }
leg("topleft", legend = paste0("p0 = ", p0s), col = cols, pch = pchs, lwd = 1.6)
title_left("Efficient fraction, Weibull"); letter("c"); dev.off()

## ---------------- Figure 2: simulation (2 x 2) ----------------
S <- read.csv(file.path(SUM, "summary_S.csv")); SB <- read.csv(file.path(SUM, "summary_B.csv")); SL <- read.csv(file.path(SUM, "summary_L.csv"))
ns <- sort(unique(S$n[S$study == "S1"])); P0 <- 0.5
ramp <- setNames(c("#c6d4e6", "#8fadd2", "#5585bd", "#2b5d9c", "#0f3566")[seq_along(ns) + 5 - length(ns)], ns)
open_png("fig2_simulation.png", 5.4); par(mfrow = c(2, 2), mar = c(3.2, 3.6, 2, 0.9), cex = 1)
a <- S[S$study == "S1" & S$rho == 0 & S$p0 == P0, ]; a <- a[order(a$u_tau), ]
plot(NA, xlim = c(0.78, 1.01), ylim = range(c(1, a$IF_emp, a$IF_P), na.rm = TRUE), xlab = expression("Latency reached, " * u[tau]),
     ylab = "SE inflation of cure fraction"); abline(h = 1, col = GR, lwd = 0.6)
for (n in ns) { d <- a[a$n == n, ]; points(d$u_tau, d$IF_emp, pch = 16, col = ramp[as.character(n)], cex = 0.8) }
d <- a[a$n == max(ns), ]; lines(d$u_tau, d$IF_P, lwd = 1.2)
leg("topright", legend = c(paste0("n = ", ns), "asymptotic"), pch = c(rep(16, length(ns)), NA), lty = c(rep(NA, length(ns)), 1), col = c(ramp, "black"))
title_left(expression("Follow-up inflation, " * p[0] == 0.5)); letter("a")
lx <- function(d, y, se, col, pch, lty = 1) { d <- d[order(d$n), ]; lines(d$n, d[[y]], col = col, lty = lty, lwd = 1.2)
  points(d$n, d[[y]], col = col, pch = pch, cex = 0.8); bars(d$n, d[[y]], d[[se]], col) }
plot(NA, xlim = range(ns), ylim = c(0, 0.25), log = "x", xaxt = "n", xlab = "Sample size, n", ylab = expression("Rejection rate of " * rho == 0))
axis(1, at = ns); abline(h = 0.05, col = GR, lwd = 0.6)
lx(S[S$study == "S1" & S$rho == 0 & S$u_tau == 1 & S$p0 == P0, ], "reject", "mcse_reject", DK, 16)
lx(SB[SB$rho == 0 & SB$p0 == P0, ], "reject_boot", "mcse_boot", G, 17)
leg("topright", legend = c(expression("asymptotic " * chi[1]^2), "parametric bootstrap"), col = c(DK, G), pch = c(16, 17), lty = 1)
title_left(expression("Size, " * u[tau] == 1)); letter("b")
par(mar = c(3.2, 3.6, 2, 4.2))
plot(NA, xlim = c(50, 5000), ylim = c(0, 1), log = "x", xaxt = "n", xlab = "Sample size, n", ylab = "Rejection rate")
axis(1, at = c(50, 200, 1000, 5000)); abline(h = c(0.5, 0.8), col = GR, lwd = 0.6, lty = 3)
f2 <- S[S$study == "S2" & S$rho == 2 & S$u_tau == 1 & S$p0 == P0, ]; f2 <- f2[order(f2$n), ]
lx(f2, "reject", "mcse_reject", B, 15); lines(f2$n, f2$power_asym, col = B, lty = 2, lwd = 1)
for (tg in c(0.5, 0.8)) { d <- SL[SL$target == tg & SL$p0 == P0, ]; d <- d[order(d$n), ]
  lx(d, "reject_rho", "mcse_reject", O, if (tg == 0.5) 1 else 2, lty = if (tg == 0.5) 1 else 4)
  text(5000, d$reject_rho[nrow(d)], paste0("target ", tg), pos = 4, offset = 0.6, cex = 7 / 9, col = O, xpd = NA) }
leg("topleft", legend = c(expression(rho == 2 * ", empirical"), expression(rho == 2 * ", asymptotic"), "local alternatives"),
    col = c(B, B, O), pch = c(15, NA, 1), lty = c(1, 2, 1))
title_left("Power, test of the Poisson law"); letter("c")
par(mar = c(3.2, 3.6, 2, 0.9))
cc <- S[S$study == "S1" & S$rho == 0 & S$p0 == P0 & S$u_tau == 0.9, ]; cc <- cc[order(cc$n), ]
mc <- function(p) sqrt(p * (1 - p) / cc$reps)
plot(NA, xlim = range(ns), ylim = c(min(0.85, cc$cov_work - 0.01), 0.98), log = "x", xaxt = "n", xlab = "Sample size, n", ylab = "Coverage of 95% interval")
axis(1, at = ns); abline(h = 0.95, col = GR, lwd = 0.6)
lines(cc$n, cc$cov_pois, col = B, lwd = 1.2); points(cc$n, cc$cov_pois, col = B, pch = 16, cex = 0.8); bars(cc$n, cc$cov_pois, mc(cc$cov_pois), B)
lines(cc$n, cc$cov_work, col = O, lwd = 1.2, lty = 2); points(cc$n, cc$cov_work, col = O, pch = 15, cex = 0.8); bars(cc$n, cc$cov_work, mc(cc$cov_work), O)
leg("bottomright", legend = c("Poisson fit", "dispersed fit"), col = c(B, O), pch = c(16, 15), lty = c(1, 2))
title_left(expression("Cure-fraction interval, " * u[tau] == 0.9)); letter("d"); dev.off()

## ---------------- Figure 3: Kaplan-Meier with fitted curves, numbers at risk ----------------
km <- read.csv(file.path(FD, "km.csv")); cu <- read.csv(file.path(FD, "curves.csv")); nar <- read.csv(file.path(T6, "numbers_at_risk.csv"))
tmaxE <- 9.64  # E1684 maximum follow-up (tables6/notes.txt)
kmstep <- function(k, col) lines(c(0, k$time), c(1, k$surv), type = "s", col = adjustcolor(col, 0.5), lwd = 0.9)
risk <- function(ds, grps, cols, labs, tt) {
  x <- nar[nar$dataset == ds & nar$time %in% tt, ]; off <- 0.035 * diff(par("usr")[1:2])
  for (j in seq_along(grps)) { r <- x[x$group == grps[j], ]
    mtext(labs[j], side = 1, line = 3.1 + j * 0.85, at = par("usr")[1] - off, adj = 1, cex = 7 / 9, col = cols[j])
    mtext(r$n_risk, side = 1, line = 3.1 + j * 0.85, at = r$time, cex = 7 / 9, col = cols[j]) }
  mtext("At risk", side = 1, line = 3.1, at = par("usr")[1] - off, adj = 1, cex = 7 / 9, col = TX) }
open_png("fig3_realdata_curves.png", 3.3); layout(matrix(1:2, 1), widths = c(1, 1.15)); par(cex = 1)
par(mar = c(6.2, 6.4, 2, 0.6))
plot(NA, xlim = c(0, 17.5), ylim = c(0, 1), xlab = "Years", ylab = "Relapse-free survival")
for (g in 0:1) { col <- c(B, O)[g + 1]; kmstep(km[km$dataset == "Wilms" & km$group == g, ], col)
  x <- cu[cu$dataset == "Wilms" & cu$grp == g, ]; lines(x$time, x$surv, col = col, lwd = 1.6) }
leg("bottomleft", legend = c("Favorable histology", "Unfavorable histology"), col = c(B, O), lwd = 1.6)
risk("Wilms", c("0", "1"), c(B, O), c("Fav.", "Unfav."), c(0, 2, 5, 10, 15))
title_left("Wilms tumor (n = 4028), lognormal"); letter("a")
par(mar = c(6.2, 3.6, 2, 0.6))
plot(NA, xlim = c(0, 40), ylim = c(0, 1), xlab = "Years", ylab = "")
rect(tmaxE, -0.1, 41.6, 1.1, col = adjustcolor(GR, 0.15), border = NA)
for (g in 0:1) { col <- c(B, O)[g + 1]; kmstep(km[km$dataset == "E1684" & km$group == g, ], col)
  for (dd in c("lognormal", "gengamma")) { x <- cu[cu$dataset == "E1684" & cu$grp == g & cu$latency == dd, ]
    lines(x$time, x$surv, col = col, lwd = if (dd == "lognormal") 1.6 else 1.1, lty = if (dd == "lognormal") 1 else 2) } }
text(tmaxE + 1, 0.97, "extrapolated beyond\nfollow-up", adj = c(0, 1), cex = 7 / 9, col = TX)
leg("bottomleft", legend = c("Observation", "Interferon"), col = c(B, O), lwd = 1.6)
leg("topright", inset = c(0, 0.2), legend = c("Kaplan-Meier", "lognormal latency", "gen. gamma latency"),
    col = c(adjustcolor("black", 0.5), "black", "black"), lwd = c(0.9, 1.6, 1.1), lty = c(1, 1, 2))
risk("E1684", c("0", "1"), c(B, O), c("Obs.", "IFN"), c(0, 5, 9))
title_left("E1684 melanoma (n = 285), Poisson law"); letter("b"); dev.off()

## ---------------- Figure 4: follow-up and E1684 ----------------
Tt <- read.csv(file.path(T6, "truncation_study.csv")); C <- read.csv(file.path(T6, "cure_contrasts.csv")); C <- C[C$dataset == "E1684", ]
L <- read.csv(file.path(T6, "law_tests.csv")); L <- L[L$dataset == "E1684", ]; U <- read.csv(file.path(T6, "e1684_finite_time.csv"))
CF <- read.csv(file.path(T6, "cure_fractions.csv")); CF <- CF[CF$dataset == "E1684", ]
Tt <- Tt[Tt$tau < ave(Tt$tau, Tt$dataset, FUN = max), ]
open_png("fig4_followup.png", 3.1); layout(matrix(1:3, 1), widths = c(1, 1.15, 1.1)); par(cex = 1)
par(mar = c(3.2, 3.4, 2, 0.8))
lim <- range(c(0.5, Tt$IF_pred_trunc, Tt$IF_pred_full, Tt$IF_obs)) * c(0.95, 1.1)
plot(NA, xlim = lim, ylim = lim, log = "xy", xaxt = "n", yaxt = "n", xlab = "Predicted SE inflation", ylab = "Estimated SE inflation")
axis(1, at = c(0.5, 1, 2, 5, 10)); axis(2, at = c(0.5, 1, 2, 5, 10)); abline(0, 1, col = GR, lwd = 0.8)
w <- Tt$dataset == "Wilms"
points(Tt$IF_pred_trunc, Tt$IF_obs, pch = ifelse(w, 16, 15), col = B)
points(Tt$IF_pred_full, Tt$IF_obs, pch = ifelse(w, 1, 0), col = O, lwd = 1.1)
leg("topleft", legend = c(expression(hat(u)[tau] * " from truncated fit"), expression(hat(u)[tau] * " from full-data fit"), "Wilms (circle), BMT (square)"),
    pch = c(16, 1, NA), col = c(B, O, NA))
title_left("Truncated follow-up"); letter("a")
ord <- c("weibull", "loglogistic", "lognormal", "gengamma"); lab <- c("Weibull", "log-logistic", "lognormal", "gen. gamma")
par(mar = c(3.2, 5.6, 2, 0.6))
plot(NA, xlim = c(0, 0.6), ylim = c(4.6, -0.6), yaxt = "n", xlab = "Cure fraction (95% CI)", ylab = "")
axis(2, at = 1:4, labels = lab)
for (i in 1:4) for (law in c("poisson", "nb")) { r <- C[C$latency == ord[i] & C$law == law, ]; dy <- if (law == "poisson") -0.2 else 0.2
  pch <- if (law == "poisson") 16 else 23
  segments(r$lo_ref, i + dy - 0.08, r$hi_ref, i + dy - 0.08, col = B); points(r$p0_ref, i + dy - 0.08, pch = pch, col = B, bg = "white")
  segments(r$lo_cmp, i + dy + 0.08, r$hi_cmp, i + dy + 0.08, col = O); points(r$p0_cmp, i + dy + 0.08, pch = pch, col = O, bg = "white") }
leg("top", legend = c("Observation", "Interferon", "Poisson law", "dispersed law"), col = c(B, O, "black", "black"),
    pch = c(16, 16, 16, 23), pt.bg = "white", ncol = 2, x.intersp = 0.6)
title_left("E1684 cure fractions"); letter("b")
par(mar = c(3.2, 1.6, 2, 4.6))
plot(NA, xlim = c(-0.1, 0.3), ylim = c(4.6, -0.6), yaxt = "n", xlab = "Interferon minus observation", ylab = "")
abline(v = 0, col = GR, lwd = 0.6)
for (i in 1:4) { r <- C[C$latency == ord[i] & C$law == "poisson", ]
  segments(r$diff_lo, i - 0.12, r$diff_hi, i - 0.12, col = DK); points(r$diff, i - 0.12, pch = 16, col = DK)
  s5 <- U[U$latency == ord[i] & U$law == "poisson" & U$quantity == "survival" & U$time == 5, ]
  segments(s5$lower, i + 0.12, s5$upper, i + 0.12, col = G); points(s5$difference, i + 0.12, pch = 17, col = G)
  q <- CF[CF$latency == ord[i], ]
  mtext(bquote(atop(Delta * "AIC " * .(sprintf("%.1f", L$dAIC_pois_all[L$latency == ord[i]])), hat(u)[tau] == .(sprintf("%.2f", min(q$u_tau))))),
        side = 4, at = i, las = 1, line = 0.2, cex = 6.8 / 9, col = "#333333") }
leg("top", legend = c("cure fraction", "survival at 5 years"), col = c(DK, G), pch = c(16, 17))
title_left("Contrasts, Poisson law"); letter("c"); dev.off()
graphics.off(); cat("figures written\n")
