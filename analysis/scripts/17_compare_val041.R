#!/usr/bin/env Rscript
## Paired comparison of the 0.4.1 re-runs (results41/, val_gg/) with the stored 0.4.0 results (results3/).
## Writes val_N.csv, val_T.csv, val_Z.csv, val_GG.csv and prints an overall summary (val_summary.txt).
vt <- read.csv("val_tasks.csv"); crit <- qchisq(0.95, 1)
rd <- function(dir, s) { f <- sprintf("%s/%s_%04d.csv", dir, s, vt$task[vt$study == s]); f <- f[file.exists(f)]
  do.call(rbind, lapply(f, read.csv)) }
pair <- function(s) { a <- rd("results3", s); b <- rd("results41", s)
  m <- merge(a, b, by = c("cell", "rep"), suffixes = c("_040", "_041"))
  cat(s, ": paired replicates", nrow(m), "of", nrow(b), "re-run\n"); m }
mx <- function(x) if (any(is.finite(x))) max(abs(x), na.rm = TRUE) else NA
dif <- function(x, y) mean(xor(x, y), na.rm = TRUE)                     # proportion of differing decisions
nadiff <- function(x, y) mean(xor(is.finite(x), is.finite(y)))           # one version defined, the other not
sink("val_summary.txt", split = TRUE)

## ---- N: numerical ranges A-D ----
m <- pair("N")
N <- do.call(rbind, lapply(split(m, m$cell), function(d) do.call(rbind, lapply(c("A", "B", "C", "D"), function(b) {
  g <- function(v, s) d[[paste0(v, "_", b, "_", s)]]
  cov <- function(s) mean(g("lo", s) <= d$p0_040 & d$p0_040 <= g("hi", s), na.rm = TRUE)
  data.frame(cell = d$cell[1], n = d$n_040[1], p0 = d$p0_040[1], u_tau = d$u_tau_040[1], rho = d$rho_040[1], range = b,
             reps = nrow(d), max_dLRT = mx(g("LRT", "041") - g("LRT", "040")),
             decisions_differ = dif(g("LRT", "040") > crit, g("LRT", "041") > crit),
             fit_status_differ = nadiff(g("LRT", "040"), g("LRT", "041")),
             max_dp0 = mx(g("p0", "041") - g("p0", "040")),
             atb_040 = mean(g("atb", "040"), na.rm = TRUE), atb_041 = mean(g("atb", "041"), na.rm = TRUE),
             cover_040 = cov("040"), cover_041 = cov("041"))
}))))
## true cure fraction is the design value p0 (column p0_040 above is the design p0 merged from 0.4.0)
print(N, digits = 3); write.csv(N, "val_N.csv", row.names = FALSE)

## ---- T: bootstrap ----
m <- pair("T")
T <- do.call(rbind, lapply(split(m, m$cell), function(d) data.frame(
  cell = d$cell[1], n = d$n_040[1], p0 = d$p0_040[1], cens = d$cens_040[1], reps = nrow(d),
  max_dLRT = mx(d$LRT_041 - d$LRT_040),
  size_boot_040 = mean(d$p_boot_040 < 0.05, na.rm = TRUE), size_boot_041 = mean(d$p_boot_041 < 0.05, na.rm = TRUE),
  boot_decisions_differ = dif(d$p_boot_040 < 0.05, d$p_boot_041 < 0.05),
  size_bscore_040 = mean(d$p_boot_score_040 < 0.05, na.rm = TRUE), size_bscore_041 = mean(d$p_boot_score_041 < 0.05, na.rm = TRUE),
  bscore_decisions_differ = dif(d$p_boot_score_040 < 0.05, d$p_boot_score_041 < 0.05),
  score_undef_040 = mean(!is.finite(d$score_040)), score_undef_041 = mean(!is.finite(d$score_041)),
  boot_atb_040 = mean(d$boot_atb_040, na.rm = TRUE), boot_atb_041 = mean(d$boot_atb_041, na.rm = TRUE),
  min_B_score = suppressWarnings(min(d$B_score, na.rm = TRUE)),
  prop_B_score_lt80 = mean(d$B_score < 0.8 * 499, na.rm = TRUE))))
print(T, digits = 3); write.csv(T, "val_T.csv", row.names = FALSE)

## ---- Z: efficient-score test ----
m <- pair("Z")
Z <- do.call(rbind, lapply(split(m, m$cell), function(d) data.frame(
  cell = d$cell[1], n = d$n_040[1], p0 = d$p0_040[1], u_tau = d$u_tau_040[1], rho = d$rho_040[1], dist = d$dist_040[1],
  reps = nrow(d), max_dLRT = mx(d$LRT_041 - d$LRT_040), max_dscore = mx(d$score_041 - d$score_040),
  lrt_decisions_differ = dif(d$LRT_040 > crit, d$LRT_041 > crit),
  score_decisions_differ = dif(d$score_040 > crit, d$score_041 > crit),
  score_undef_040 = mean(!is.finite(d$score_040)), score_undef_041 = mean(!is.finite(d$score_041)),
  rej_lrt_040 = mean(d$LRT_040 > crit, na.rm = TRUE), rej_lrt_041 = mean(d$LRT_041 > crit, na.rm = TRUE),
  rej_score_040 = mean(d$score_040 > crit, na.rm = TRUE), rej_score_041 = mean(d$score_041 > crit, na.rm = TRUE))))
print(Z, digits = 3); write.csv(Z, "val_Z.csv", row.names = FALSE)

## ---- generalized-gamma fits to lognormal data ----
f <- list.files("val_gg", "^cell_\\d+\\.csv$", full.names = TRUE)
if (length(f)) { g <- do.call(rbind, lapply(f, read.csv))
  GG <- do.call(rbind, lapply(split(g, g$cell), function(d) data.frame(
    cell = d$cell[1], n = d$n[1], p0 = d$p0[1], u_tau = d$u_tau[1], reps = sum(complete.cases(d$LRT_040, d$LRT_041)),
    max_dll0 = mx(d$ll0_041 - d$ll0_040), max_dll1 = mx(d$ll1_041 - d$ll1_040), max_dLRT = mx(d$LRT_041 - d$LRT_040),
    decisions_differ = dif(d$LRT_040 > crit, d$LRT_041 > crit), fit_status_differ = nadiff(d$LRT_040, d$LRT_041),
    max_dp0_pois = mx(d$p0_pois_041 - d$p0_pois_040), max_dp0_nb = mx(d$p0_nb_041 - d$p0_nb_040),
    atb_040 = mean(d$atb_040, na.rm = TRUE), atb_041 = mean(d$atb_041, na.rm = TRUE))))
  print(GG, digits = 3); write.csv(GG, "val_GG.csv", row.names = FALSE) }

cat("\n==== overall ====\n")
cat(sprintf("N: max |dLRT| %.4g, max decisions differ %.4f, max fit-status differ %.4f, max |dp0| %.4g, max |d coverage| %.4f\n",
            max(N$max_dLRT, na.rm = TRUE), max(N$decisions_differ), max(N$fit_status_differ), max(N$max_dp0, na.rm = TRUE),
            max(abs(N$cover_041 - N$cover_040), na.rm = TRUE)))
cat(sprintf("T: max |dLRT| %.4g, bootstrap decisions differ <= %.4f, score-bootstrap decisions differ <= %.4f, max |d size| %.4f, samples with < 80%% valid score resamples <= %.4f\n",
            max(T$max_dLRT, na.rm = TRUE), max(T$boot_decisions_differ), max(T$bscore_decisions_differ, na.rm = TRUE),
            max(abs(T$size_boot_041 - T$size_boot_040)), max(T$prop_B_score_lt80, na.rm = TRUE)))
cat(sprintf("Z: max |dLRT| %.4g, max |dscore| %.4g, LRT decisions differ <= %.4f, score decisions differ <= %.4f, max |d undefined| %.4f\n",
            max(Z$max_dLRT, na.rm = TRUE), max(Z$max_dscore, na.rm = TRUE), max(Z$lrt_decisions_differ),
            max(Z$score_decisions_differ, na.rm = TRUE), max(abs(Z$score_undef_041 - Z$score_undef_040))))
if (exists("GG")) cat(sprintf("GG: max |dLRT| %.4g, decisions differ <= %.4f, max |dp0_nb| %.4g\n",
            max(GG$max_dLRT, na.rm = TRUE), max(GG$decisions_differ), max(GG$max_dp0_nb, na.rm = TRUE)))
sink()
