# make_figures.R -- figures for the paper, from results/*.csv.   Run from gm_R/:  Rscript R/make_figures.R
dir.create("paper/figures", recursive = TRUE, showWarnings = FALSE)
cig  <- read.csv("results/cig_main.csv"); cig <- rbind(cig, read.csv("results/cig_m1b.csv"))
roc  <- read.csv("results/cig_roc_main.csv")
d1   <- read.csv("results/dag_m1.csv"); d2 <- read.csv("results/dag_m2.csv")
sw   <- read.csv("results/dag_sweep.csv"); sw2 <- read.csv("results/dag_sweep2.csv"); f2 <- read.csv("results/dag_full2.csv")

COL <- c("GMTS-ua" = "#2a78d6", "SIN" = "#eb6834", "BIC" = "#1baf7a", "BH" = "#6250d6", "FULL" = "#e87ba4",
         "ORACLE" = "#52514e", "GMTS-Bonf" = "#c98500", "GMTS-ua@0.5" = "#8c6bb1")
PCH <- c("GMTS-ua" = 16, "SIN" = 15, "BIC" = 17, "BH" = 18, "FULL" = 4, "ORACLE" = 1, "GMTS-Bonf" = 8, "GMTS-ua@0.5" = 3)
LTY <- c("GMTS-ua" = 1, "SIN" = 2, "BIC" = 3, "BH" = 4, "FULL" = 1, "ORACLE" = 5, "GMTS-Bonf" = 6, "GMTS-ua@0.5" = 1)
LAB <- c("GMTS-ua" = expression(paste("GMTS ", alpha, "=0.05")), "SIN" = "SIN", "BIC" = expression(paste("BIC cutoff ", sqrt(log~n))),
         "BH" = "BH (q=0.05)", "FULL" = "no CIG (BIC only)", "ORACLE" = "oracle CIG", "GMTS-Bonf" = "Bonferroni",
         "GMTS-ua@0.5" = expression(paste("GMTS ", alpha, "=0.5")))
pal <- function(m) COL[m]
par_std <- function() par(mar = c(4.2, 4.4, 2.2, 0.8), mgp = c(2.6, .7, 0), las = 1, cex.axis = .85, cex.lab = .95, bty = "l")

## Figure 1: ROC (alpha sweep) with operating points
pdf("paper/figures/fig_roc.pdf", width = 8.2, height = 3.7)
par(mfrow = c(1, 2)); par_std()
for (cell in list(c("M1", 200), c("R7", 500))) {
  r <- roc[roc$model == cell[1] & roc$n == as.numeric(cell[2]), ]; r <- r[order(r$FPR), ]
  xmax <- 0.15
  plot(r$FPR, r$TPR, type = "l", lwd = 2, col = "grey55", xlim = c(0, xmax), ylim = c(if (cell[1] == "M1") .3 else 0, 1),
       xlab = "False-positive rate", ylab = "True-positive rate", main = sprintf("Model %s, n = %s", sub("M", "", cell[1]), cell[2]), font.main = 1, cex.main = .95)
  grid(col = "grey90", lty = 1)
  lines(r$FPR, r$TPR, lwd = 2, col = "grey55")
  s <- cig[cig$model == cell[1] & cig$n == as.numeric(cell[2]) & cig$errors == "gaussian", ]
  for (mt in c("GMTS-ua", "BH", "BIC", "SIN", "GMTS-Bonf")) {
    v <- s[s$method == mt, ]; points(v$FPR, v$TPR, pch = PCH[mt], col = pal(mt), cex = 1.3, lwd = 1.5)
  }
  if (cell[1] == "M1") legend("bottomright", c(expression(paste("ROC (sweep of ", alpha, ")")), expression(paste("GMTS ", alpha, "=0.05")), expression("BH"), expression("BIC cutoff"), expression("SIN"), expression("Bonferroni")), bty = "n", cex = .8,
                              lwd = c(2, NA, NA, NA, NA, NA), pch = c(NA, PCH[c("GMTS-ua", "BH", "BIC", "SIN", "GMTS-Bonf")]),
                              col = c("grey55", pal(c("GMTS-ua", "BH", "BIC", "SIN", "GMTS-Bonf"))))
}
invisible(dev.off())

## Figure 2: TPR and FPR against n
pdf("paper/figures/fig_fpr_n.pdf", width = 8.2, height = 6.2)
par(mfrow = c(2, 2)); par_std()
for (what in c("FPR", "TPR")) for (mdl in c("M1", "R7")) {
  d <- cig[cig$model == mdl & cig$errors == "gaussian", ]
  ms <- c("GMTS-ua", "BH", "BIC", "SIN")
  yl <- if (what == "FPR") c(0, .075) else c(0, 1)
  plot(NA, xlim = range(d$n), ylim = yl, log = "x", xlab = "Sample size n", ylab = if (what == "FPR") "False-positive rate" else "True-positive rate",
       main = sprintf("Model %s", sub("M", "", mdl)), font.main = 1, cex.main = .95)
  grid(col = "grey90", lty = 1)
  if (what == "FPR") abline(h = .05, lty = 3, col = "grey40")
  for (mt in ms) { v <- d[d$method == mt, ]; v <- v[order(v$n), ]
    lines(v$n, v[[what]], col = pal(mt), lty = LTY[mt], lwd = 2); points(v$n, v[[what]], col = pal(mt), pch = PCH[mt], cex = .8) }
  if (what == "FPR" && mdl == "M1") legend("topright", c(expression(paste("GMTS ", alpha, "=0.05")), expression("BH"), expression("BIC cutoff"), expression("SIN")), bty = "n", cex = .8,
                                           col = pal(ms), lty = LTY[ms], pch = PCH[ms], lwd = 2)
}
invisible(dev.off())

## Figure 3: exact DAG-class recovery, Models 1 and 1b
pdf("paper/figures/fig_dag_m1.pdf", width = 8.2, height = 3.7)
par(mfrow = c(1, 2)); par_std()
for (mdl in c("M1", "M1b")) {
  d <- d1[d1$model == mdl, ]; ms <- c("ORACLE", "FULL", "GMTS-ua", "SIN", "BIC")
  plot(NA, xlim = range(d$n), ylim = c(0, 1), log = "x", xlab = "Sample size n", ylab = "Share of runs recovering the true DAG class",
       main = if (mdl == "M1") expression(paste("Model 1 (", sigma[y]^2, " = 0.04)")) else expression(paste("Model 1b (", sigma[y]^2, " = 0.4)")), font.main = 1, cex.main = .95)
  grid(col = "grey90", lty = 1)
  for (mt in ms) { v <- d[d$method == mt, ]; v <- v[order(v$n), ]
    lines(v$n, v$equiv, col = pal(mt), lty = LTY[mt], lwd = 2); points(v$n, v$equiv, col = pal(mt), pch = PCH[mt], cex = .8) }
  if (mdl == "M1") legend("bottomright", LAB[ms], bty = "n", cex = .8, col = pal(ms), lty = LTY[ms], pch = PCH[ms], lwd = 2)
}
invisible(dev.off())

## Figure 4: R7 skeleton errors
pdf("paper/figures/fig_dag_m2.pdf", width = 5.2, height = 4.3)
par_std()
ms <- c("ORACLE", "FULL", "GMTS-ua@0.5", "GMTS-ua", "BIC", "SIN")
get <- function(mt) {
  if (mt == "FULL") { v <- f2[f2$method == "FULL", ]; v <- data.frame(n = v$n, y = v$SHD_skel) }
  else if (mt == "GMTS-ua@0.5") { v <- sw2[sw2$method == "GMTS-ua@0.5", ]; v <- data.frame(n = v$n, y = v$SHD_skel) }
  else { v <- d2[d2$method == mt, ]; v <- data.frame(n = v$n, y = v$SHD_skel) }
  v[order(v$n), ]
}
plot(NA, xlim = c(200, 50000), ylim = c(0, 72), log = "x", xlab = "Sample size n", ylab = "Skeleton errors (missing + extra edges)")
grid(col = "grey90", lty = 1)
for (mt in ms) { v <- get(mt); lines(v$n, v$y, col = pal(mt), lty = LTY[mt], lwd = 2); points(v$n, v$y, col = pal(mt), pch = PCH[mt], cex = .8) }
legend("topright", LAB[ms], bty = "n", cex = .8, col = pal(ms), lty = LTY[ms], pch = PCH[ms], lwd = 2)
invisible(dev.off())

## Figure 5: sensitivity to the screening level (Models 1 and 1b)
pdf("paper/figures/fig_sweep.pdf", width = 8.2, height = 3.7)
par(mfrow = c(1, 2)); par_std()
ns <- c(100, 200, 500, 1000, 2000); cols <- c("#6250d6", "#2a78d6", "#1baf7a", "#eb6834", "#52514e")
for (mdl in c("M1", "M1b")) {
  d <- sw[sw$model == mdl, ]
  al <- c(.01, .05, .1, .2, .3, .5)
  plot(NA, xlim = c(.01, 1.15), ylim = c(0, 1), log = "x", xlab = expression(paste("Screening level ", alpha, " (1 = no CIG)")),
       ylab = "Share of runs recovering the true DAG class", main = if (mdl == "M1") "Model 1" else "Model 1b", font.main = 1, cex.main = .95)
  grid(col = "grey90", lty = 1)
  for (i in seq_along(ns)) {
    y <- sapply(al, function(a) d$equiv[d$n == ns[i] & d$method == paste0("GMTS-ua@", a)])
    yf <- d$equiv[d$n == ns[i] & d$method == "FULL"]; yo <- d$equiv[d$n == ns[i] & d$method == "ORACLE"]
    lines(c(al, 1), c(y, yf), col = cols[i], lwd = 2); points(c(al, 1), c(y, yf), col = cols[i], pch = 16, cex = .7)
    segments(.01, yo, .012, yo, col = cols[i], lwd = 2, lty = 5)
  }
  if (mdl == "M1") legend("bottomright", paste("n =", ns), bty = "n", cex = .8, col = cols, lwd = 2, pch = 16)
}
invisible(dev.off())
cat("figures written\n")
