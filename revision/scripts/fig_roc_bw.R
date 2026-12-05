# fig_roc_bw.R -- black-and-white version of the ROC figure (ANZJS requires figures without colour). Run from archive/.
cig <- read.csv("results/cig_main.csv"); cig <- rbind(cig, read.csv("results/cig_m1b.csv")); roc <- read.csv("results/cig_roc_main.csv")
PCH <- c("GMTS-ua" = 16, "BH" = 18, "BIC" = 17, "SIN" = 15, "GMTS-Bonf" = 8); out <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "fig_roc_bw.pdf"
pdf(out, width = 8.2, height = 3.7); par(mfrow = c(1, 2), mar = c(4.2, 4.4, 2.2, 0.8), mgp = c(2.6, .7, 0), las = 1, cex.axis = .85, cex.lab = .95, bty = "l")
for (cell in list(c("M1", 200), c("R7", 500))) {
  r <- roc[roc$model == cell[1] & roc$n == as.numeric(cell[2]), ]; r <- r[order(r$FPR), ]
  plot(r$FPR, r$TPR, type = "l", lwd = 2, col = "grey60", xlim = c(0, 0.15), ylim = c(if (cell[1] == "M1") .3 else 0, 1),
       xlab = "False-positive rate", ylab = "True-positive rate", main = sprintf("Model %s, n = %s", sub("M", "", cell[1]), cell[2]), font.main = 1, cex.main = .95)
  s <- cig[cig$model == cell[1] & cig$n == as.numeric(cell[2]) & cig$errors == "gaussian", ]
  for (mt in names(PCH)) { v <- s[s$method == mt, ]; points(v$FPR, v$TPR, pch = PCH[mt], col = "black", cex = 1.3, lwd = 1.5) }
  if (cell[1] == "M1") legend("bottomright", c(expression(paste("ROC (sweep of ", alpha, ")")), expression(paste(italic(t), "-test, ", alpha, " = 0.05")), "Benjamini-Hochberg", "BIC cutoff", "SIN", "Bonferroni"),
    bty = "n", cex = .8, lwd = c(2, NA, NA, NA, NA, NA), pch = c(NA, PCH), col = c("grey60", rep("black", 5)))
}
invisible(dev.off())
