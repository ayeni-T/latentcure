## Figures 1-4 for the revision (base R graphics + latentcure >= 0.3.0).
## Needs: tables2/, figdata2/ (04_real_data.R), sim_summary.csv (first simulation), summary_B.csv and
## summary_L.csv (07_summarise_DLBX.R).  Writes fig1_theory.png ... fig4_followup.png, 7.2 in wide, 400 dpi.
suppressPackageStartupMessages(library(latentcure))
B <- "#1b4f8a"; O <- "#c0612b"; G <- "#4b8b3b"; R2 <- "#b2182b"; GR <- "#9a9a9a"; TX <- "#6B6B6B"; DK <- "#4d4d4d"
open_png <- function(file, h) {
  png(file, width = 7.2, height = h, units = "in", res = 400, pointsize = 9,
      type = if (capabilities("cairo")) "cairo" else "Xlib")
  par(mgp = c(2, 0.5, 0), tcl = -0.3, las = 1, bty = "l", cex.axis = 7 / 9, cex.lab = 1, cex.main = 1, font.main = 1)
}
title_left <- function(txt) title(main = txt, adj = 0, line = 0.6)
letter <- function(l) text(grconvertX(0.012, "nfc", "user"), grconvertY(0.975, "nfc", "user"), l, xpd = NA, font = 2, cex = 10 / 9, adj = c(0, 1))
leg <- function(...) legend(..., bty = "n", cex = 7 / 9)
bars <- function(x, p, se, col) arrows(x, pmax(p - 1.96 * se, 0), x, pmin(p + 1.96 * se, 1), angle = 90, code = 3, length = 0.02, col = col, lwd = 0.8)

## ---------------- Figure 1: theory (Weibull latency) ----------------
us <- c(seq(0.70, 0.99, by = 0.01), 0.995, 0.999, 1)
th <- do.call(rbind, lapply(c(0.2, 0.4, 0.6), function(p0) {
  full <- followup_inflation(p0, 1, "weibull", "poisson")$sd_per_patient
  data.frame(p0 = p0, u = us,
             IF_pois = followup_inflation(p0, us, "weibull", "poisson")$sd_per_patient / full,
             IF_disp = followup_inflation(p0, us, "weibull", "nb")$sd_per_patient / full,
             R_rho = sapply(us, function(u) cure_information(p0, u, "weibull", "nb")$R))
}))
write.csv(th, "fig1_theory_values.csv", row.names = FALSE)
cols <- c(B, O, G); pchs <- c(16, 15, 17); p0s <- c(0.2, 0.4, 0.6); mk <- us %in% us[seq(1, length(us), 6)]
open_png("fig1_theory.png", 2.9); par(mfrow = c(1, 2), mar = c(3.2, 3.6, 2, 0.8), cex = 1)
plot(NA, xlim = c(0.7, 1), ylim = c(0.95, 8), log = "y", xlab = expression("Latency reached by end of follow-up, " * u[tau]),
     ylab = "SE inflation of cure fraction", yaxt = "n")
axis(2, at = c(1, 1.5, 2, 3, 5, 7), labels = c("1", "1.5", "2", "3", "5", "7")); abline(h = 1, col = GR, lwd = 0.6)
for (i in 1:3) { d <- th[th$p0 == p0s[i], ]
  lines(d$u, d$IF_pois, col = cols[i], lwd = 1.6); points(d$u[mk], d$IF_pois[mk], col = cols[i], pch = pchs[i], cex = 0.7)
  lines(d$u, d$IF_disp, col = cols[i], lwd = 1.1, lty = 2) }
leg("topright", legend = c("Poisson law", "dispersion also estimated"), lty = c(1, 2), lwd = c(1.6, 1.1))
title_left("Follow-up duration and cure-fraction precision"); letter("a")
plot(NA, xlim = c(0.7, 1), ylim = c(0, 0.04), xlab = expression("Latency reached by end of follow-up, " * u[tau]),
     ylab = expression("Efficient fraction of " * rho * ", " * R[rho]))
for (i in 1:3) { d <- th[th$p0 == p0s[i], ]
  lines(d$u, d$R_rho, col = cols[i], lwd = 1.6); points(d$u[mk], d$R_rho[mk], col = cols[i], pch = pchs[i], cex = 0.7) }
leg("topleft", legend = paste0("p0 = ", p0s), col = cols, pch = pchs, lwd = 1.6)
title_left("Efficient-information fraction for dispersion"); letter("b"); dev.off()

## ---------------- Figure 2: simulation (2 x 2) ----------------
if (all(file.exists(c("sim_summary.csv", "summary_B.csv", "summary_L.csv")))) {
  S <- read.csv("sim_summary.csv"); SB <- read.csv("summary_B.csv"); SL <- read.csv("summary_L.csv")
  ns <- sort(unique(S$n)); P0 <- 0.5
  ramp <- setNames(c("#c6d4e6", "#8fadd2", "#5585bd", "#2b5d9c", "#0f3566")[seq_along(ns) + 5 - length(ns)], ns)
  open_png("fig2_simulation.png", 5.4); par(mfrow = c(2, 2), mar = c(3.2, 3.6, 2, 0.9), cex = 1)
  ## a: follow-up inflation
  a <- S[S$study == "S1" & S$rho == 0 & S$p0 == P0, ]; a <- a[order(a$u_tau), ]
  plot(NA, xlim = c(0.78, 1.01), ylim = range(c(1, a$IF_emp, a$IF_asym), na.rm = TRUE), xlab = expression("Latency reached, " * u[tau]),
       ylab = "SE inflation of cure fraction"); abline(h = 1, col = GR, lwd = 0.6)
  for (n in ns) { d <- a[a$n == n, ]; points(d$u_tau, d$IF_emp, pch = 16, col = ramp[as.character(n)], cex = 0.8) }
  d <- a[a$n == max(ns), ]; lines(d$u_tau, d$IF_asym, lwd = 1.2)
  leg("topright", legend = c(paste0("n = ", ns), "asymptotic"), pch = c(rep(16, length(ns)), NA), lty = c(rep(NA, length(ns)), 1),
      col = c(ramp, "black"))
  title_left(expression("Follow-up inflation, " * p[0] == 0.5)); letter("a")
  ## b: size (asymptotic vs bootstrap) and misspecified latency
  lx <- function(d, y, se, col, pch, lty = 1) { d <- d[order(d$n), ]; lines(d$n, d[[y]], col = col, lty = lty, lwd = 1.2)
    points(d$n, d[[y]], col = col, pch = pch, cex = 0.8); bars(d$n, d[[y]], d[[se]], col) }
  plot(NA, xlim = range(ns), ylim = c(0, 0.25), log = "x", xaxt = "n", xlab = "Sample size, n", ylab = expression("Rejection rate of " * rho == 0))
  axis(1, at = ns); abline(h = 0.05, col = GR, lwd = 0.6)
  s1 <- S[S$study == "S1" & S$rho == 0 & S$u_tau == 1 & S$p0 == P0, ]
  lx(s1, "reject_rho", "mcse_reject", DK, 16)
  lx(SB[SB$rho == 0 & SB$p0 == P0, ], "reject_boot", "mcse_boot", G, 17)
  leg("topright", legend = c(expression("asymptotic " * chi[1]^2), "parametric bootstrap"), col = c(DK, G), pch = c(16, 17), lty = 1)
  title_left("Size, test of the Poisson law"); letter("b")
  ## c: power, fixed and local alternatives
  plot(NA, xlim = c(50, 5000), ylim = c(0, 1), log = "x", xaxt = "n", xlab = "Sample size, n", ylab = "Rejection rate")
  axis(1, at = c(50, 200, 1000, 5000)); abline(h = c(0.5, 0.8), col = GR, lwd = 0.6, lty = 3)
  f2 <- S[S$study == "S2" & S$rho == 2 & S$u_tau == 1 & S$p0 == P0, ]; f2 <- f2[order(f2$n), ]
  lx(f2, "reject_rho", "mcse_reject", B, 15); lines(f2$n, f2$power_asym, col = B, lty = 2, lwd = 1)
  for (tg in c(0.5, 0.8)) lx(SL[SL$target == tg & SL$p0 == P0, ], "reject_rho", "mcse_reject", O, if (tg == 0.5) 1 else 2)
  leg("topleft", legend = c(expression(rho == 2 * ", empirical"), expression(rho == 2 * ", asymptotic"), "local, target 0.5 / 0.8"),
      col = c(B, B, O), pch = c(15, NA, 1), lty = c(1, 2, 1))
  title_left("Power, test of the Poisson law"); letter("c")
  ## d: coverage
  cc <- S[S$study == "S1" & S$rho == 0 & S$p0 == P0 & S$u_tau == 0.9, ]; cc <- cc[order(cc$n), ]
  mc <- function(p) sqrt(p * (1 - p) / cc$reps)
  plot(NA, xlim = range(ns), ylim = c(0.85, 0.98), log = "x", xaxt = "n",
       xlab = "Sample size, n", ylab = "Coverage of 95% interval"); axis(1, at = ns); abline(h = 0.95, col = GR, lwd = 0.6)
  lines(cc$n, cc$cov_pois, col = B, lwd = 1.2); points(cc$n, cc$cov_pois, col = B, pch = 16, cex = 0.8); bars(cc$n, cc$cov_pois, mc(cc$cov_pois), B)
  lines(cc$n, cc$cov_work, col = O, lwd = 1.2, lty = 2); points(cc$n, cc$cov_work, col = O, pch = 15, cex = 0.8); bars(cc$n, cc$cov_work, mc(cc$cov_work), O)
  leg("bottomright", legend = c("Poisson fit", "dispersed fit"), col = c(B, O), pch = c(16, 15), lty = c(1, 2))
  title_left(expression("Cure-fraction interval, " * u[tau] == 0.9)); letter("d"); dev.off()
} else message("simulation summaries not found: Figure 2 skipped")

## ---------------- Figure 3: Kaplan-Meier with fitted cure curves ----------------
LTt <- read.csv("tables2/law_tests.csv")
if (file.exists("figdata2/km.csv")) {
km <- read.csv("figdata2/km.csv"); cu <- read.csv("figdata2/curves.csv")
tmax <- max(read.csv("data/e1684.csv")$FAILTIME, na.rm = TRUE)
kmstep <- function(k, col) lines(c(0, k$time), c(1, k$surv), type = "s", col = adjustcolor(col, 0.5), lwd = 0.9)
open_png("fig3_realdata_curves.png", 2.8)
layout(matrix(1:3, 1), widths = c(1, 1, 1.25)); par(mar = c(3.2, 3.4, 2, 0.6), cex = 1)
plot(NA, xlim = c(0, 17.5), ylim = c(0, 1), xlab = "Years", ylab = "Survival probability")
for (g in 0:1) { col <- c(B, O)[g + 1]; kmstep(km[km$dataset == "Wilms" & km$group == g, ], col)
  x <- cu[cu$dataset == "Wilms" & cu$grp == g, ]; lines(x$time, x$surv, col = col, lwd = 1.6) }
leg("bottomleft", legend = c("Favorable histology", "Unfavorable histology"), col = c(B, O), lwd = 1.6)
title_left("Wilms tumor (n = 4028)"); letter("a")
par(mar = c(3.2, 2.4, 2, 0.6)); plot(NA, xlim = c(0, 7.4), ylim = c(0, 1), xlab = "Years", ylab = "")
grp <- list(c("ALL", B, "ALL"), c("AML-low", G, "AML low risk"), c("AML-high", O, "AML high risk"))
for (g in grp) { kmstep(km[km$dataset == "BMT" & km$group == g[1], ], g[2])
  x <- cu[cu$dataset == "BMT" & cu$grp == g[1], ]; lines(x$time, x$surv, col = g[2], lwd = 1.6) }
leg("bottomleft", legend = sapply(grp, `[`, 3), col = sapply(grp, `[`, 2), lwd = 1.6)
title_left("Bone marrow (n = 137)"); letter("b")
plot(NA, xlim = c(0, 40), ylim = c(0, 1), xlab = "Years", ylab = "")
for (g in 0:1) { col <- c(B, O)[g + 1]; kmstep(km[km$dataset == "E1684" & km$group == g, ], col)
  for (dd in c("lognormal", "gengamma")) { x <- cu[cu$dataset == "E1684" & cu$grp == g & cu$latency == dd, ]
    lines(x$time, x$surv, col = col, lwd = if (dd == "lognormal") 1.6 else 1.1, lty = if (dd == "lognormal") 1 else 2) } }
abline(v = tmax, col = TX, lty = 3, lwd = 0.7); text(tmax + 0.7, 0.97, "end of\nfollow-up", adj = c(0, 1), cex = 7 / 9, col = TX)
leg("bottomleft", legend = c("Observation", "Interferon"), col = c(B, O), lwd = 1.6)
leg("topright", inset = c(0, 0.18), legend = c("Kaplan-Meier", "lognormal latency", "gen. gamma latency"),
    col = c(adjustcolor("black", 0.5), "black", "black"), lwd = c(0.9, 1.6, 1.1), lty = c(1, 1, 2))
title_left("E1684 melanoma (n = 285)"); letter("c"); dev.off()
}

## ---------------- Figure 4: follow-up and E1684 contrasts ----------------
Tt <- read.csv("tables2/truncation_study.csv"); C <- read.csv("tables2/cure_contrasts.csv"); C <- C[C$dataset == "E1684", ]
L <- LTt[LTt$dataset == "E1684", ]; U <- read.csv("tables2/e1684_finite_time.csv")
Tt <- Tt[Tt$tau < ave(Tt$tau, Tt$dataset, FUN = max), ]
open_png("fig4_followup.png", 3.0); layout(matrix(1:3, 1), widths = c(1, 1.15, 1.05)); par(cex = 1)
par(mar = c(3.2, 3.4, 2, 0.8))
lim <- range(c(0.85, Tt$IF_pred, Tt$IF_obs)) * c(0.95, 1.1)
plot(NA, xlim = lim, ylim = lim, log = "xy", xaxt = "n", yaxt = "n", xlab = "Predicted SE inflation", ylab = "Estimated SE inflation")
axis(1, at = c(1, 2, 5, 10)); axis(2, at = c(1, 2, 5, 10)); abline(0, 1, col = GR, lwd = 0.8)
w <- Tt[Tt$dataset == "Wilms", ]; b <- Tt[Tt$dataset == "BMT", ]
points(w$IF_pred, w$IF_obs, pch = 16, col = B); points(b$IF_pred, b$IF_obs, pch = 0, col = O, lwd = 1.2)
leg("topleft", legend = c("Wilms tumor", "Bone marrow"), pch = c(16, 0), col = c(B, O))
title_left("Standard-error inflation"); letter("a")
ord <- c("weibull", "loglogistic", "lognormal", "gengamma"); lab <- c("Weibull", "log-logistic", "lognormal", "gen. gamma")
par(mar = c(3.2, 5.6, 2, 0.6))
plot(NA, xlim = c(0, 0.6), ylim = c(4.5, -0.5), yaxt = "n", xlab = "Cure fraction (95% CI)", ylab = "")
axis(2, at = 1:4, labels = lab)
for (i in 1:4) for (law in c("poisson", "nb")) { r <- C[C$latency == ord[i] & C$law == law, ]; dy <- if (law == "poisson") -0.08 else 0.08
  pch <- if (law == "poisson") 16 else 23
  segments(r$lo_ref, i + dy - 0.1, r$hi_ref, i + dy - 0.1, col = B); points(r$p0_ref, i + dy - 0.1, pch = pch, col = B, bg = "white")
  segments(r$lo_cmp, i + dy + 0.1, r$hi_cmp, i + dy + 0.1, col = O); points(r$p0_cmp, i + dy + 0.1, pch = pch, col = O, bg = "white") }
leg("top", legend = c("Observation", "Interferon", "Poisson law", "dispersed law"), col = c(B, O, "black", "black"),
    pch = c(16, 16, 16, 23), pt.bg = "white", ncol = 2, x.intersp = 0.6)
title_left("E1684 cure fractions"); letter("b")
par(mar = c(3.2, 1.6, 2, 3.8))
plot(NA, xlim = c(-0.3, 0.45), ylim = c(4.5, -0.5), yaxt = "n", xlab = "Interferon minus observation", ylab = "")
abline(v = 0, col = GR, lwd = 0.6)
for (i in 1:4) { r <- C[C$latency == ord[i] & C$law == "poisson", ]
  segments(r$diff_lo, i - 0.12, r$diff_hi, i - 0.12, col = DK); points(r$diff, i - 0.12, pch = 16, col = DK)
  s5 <- U[U$latency == ord[i] & U$law == "poisson" & U$quantity == "survival" & U$time == 5, ]
  segments(s5$lower, i + 0.12, s5$upper, i + 0.12, col = G); points(s5$difference, i + 0.12, pch = 17, col = G)
  up <- U[U$latency == ord[i] & U$law == "poisson", ]
  mtext(sprintf("dAIC %.1f\nu = %.2f", L$dAIC[L$latency == ord[i]], min(up$u_obs, up$u_ifn)),
        side = 4, at = i, las = 1, line = 0.3, cex = 6.5 / 9, col = "#333333") }
leg("top", legend = c("cure fraction", "survival at 5 years"), col = c(DK, G), pch = c(16, 17))
title_left("Treatment contrast"); letter("c"); dev.off()
cat("figures written\n")
