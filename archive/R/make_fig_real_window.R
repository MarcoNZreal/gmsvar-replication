# make_fig_real_window.R -- window graph of the macro fit: directed links that appear in more than 50% of the moving-block bootstrap resamples.
# Lagged links (from results/real_boot_lag.csv) go from a lagged column to the current column; contemporaneous arrows
# (results/real_boot_cc.csv, frequency with which the arrow is identified by the data) are drawn inside the current column.
nm <- c("gdp", "cons", "inv", "infl", "dtbill", "dunemp"); lab <- c("GDP", "Cons", "Inv", "Infl", "dTbill", "dUnemp"); k <- 6; thr <- 0.5
lg <- read.csv("results/real_boot_lag.csv"); lg <- lg[lg$freq > thr, ]
cc <- read.csv("results/real_boot_cc.csv"); arr <- NULL
for (r in seq_len(nrow(cc))) {
  if (cc$a_to_b_compelled[r] > thr) arr <- rbind(arr, data.frame(from = cc$a[r], to = cc$b[r], freq = cc$a_to_b_compelled[r]))
  if (cc$b_to_a_compelled[r] > thr) arr <- rbind(arr, data.frame(from = cc$b[r], to = cc$a[r], freq = cc$b_to_a_compelled[r]))
}
fit <- readRDS("results/real_gmsvar.rds")$fits[[1]]; fp <- fit$parents   # orientation in the point estimate
arr$in_fit <- mapply(function(f, t) match(f, nm) %in% fp[[match(t, nm)]], arr$from, arr$to)
xs <- c(1, 2, 3, 4.6); y <- function(v) k + 1 - match(v, nm)
bez <- function(p0, p1, p2, n = 40) { s <- seq(0, 1, length.out = n); cbind((1-s)^2*p0[1] + 2*(1-s)*s*p1[1] + s^2*p2[1], (1-s)^2*p0[2] + 2*(1-s)*s*p1[2] + s^2*p2[2]) }
draw <- function(p0, p1, p2, col, lwd, lty = 1) { B <- bez(p0, p1, p2); lines(B[, 1], B[, 2], col = col, lwd = lwd, lty = lty)
  n <- nrow(B); arrows(B[n-2, 1], B[n-2, 2], B[n, 1], B[n, 2], length = 0.09, col = col, lwd = lwd, lty = 1) }
pdf("paper/figures/fig_real_window.pdf", width = 5.6, height = 4.4); par(mar = c(0.2, 0.2, 1.1, 0.2))
plot(NA, xlim = c(0.2, 5.2), ylim = c(-0.75, k + 0.9), axes = FALSE, xlab = "", ylab = "", asp = NA)
for (j in 1:4) { text(xs[j], k + 0.75, c("t-3", "t-2", "t-1", "t")[j], cex = 1.05, font = 2)
  for (v in nm) { symbols(xs[j], y(v), circles = 0.17, inches = FALSE, add = TRUE, bg = if (j == 4) "grey88" else "white", fg = "grey40", lwd = 0.7) } }
for (v in nm) text(0.55, y(v), lab[match(v, nm)], cex = 0.95, adj = 1, xpd = NA)
for (r in seq_len(nrow(lg))) { lagcol <- 4 - lg$lag[r]; p0 <- c(xs[lagcol] + 0.17, y(lg$from[r])); p2 <- c(xs[4] - 0.17, y(lg$to[r]))
  same <- lg$from[r] == lg$to[r]
  if (same && lg$lag[r] > 1) { p0 <- c(xs[lagcol], y(lg$from[r]) + 0.17); p2 <- c(xs[4] - 0.12, y(lg$to[r]) + 0.12) }
  mid <- c((p0[1] + p2[1]) / 2, (p0[2] + p2[2]) / 2 + if (same) (if (lg$lag[r] > 1) 0.5 else 0) else 0.18 * sign(y(lg$to[r]) - y(lg$from[r])))
  wd <- 0.8 + 2.2 * (lg$freq[r] - thr) / (1 - thr) + 0.4
  draw(p0, mid, p2, col = c("#1b6ca8", "#d98a00", "#2a9d8f")[lg$lag[r]], lwd = wd)
}
for (r in seq_len(nrow(arr))) { p0 <- c(xs[4] + 0.1, y(arr$from[r]) + 0); p2 <- c(xs[4] + 0.1, y(arr$to[r])); bend <- 0.28 + 0.1 * abs(y(arr$from[r]) - y(arr$to[r]))
  p0[2] <- p0[2] - 0.15 * sign(y(arr$from[r]) - y(arr$to[r])); p2[2] <- p2[2] + 0.15 * sign(y(arr$from[r]) - y(arr$to[r]))
  draw(p0, c(xs[4] + 0.1 + bend, (p0[2] + p2[2]) / 2), p2, col = if (arr$in_fit[r]) "#b22222" else "#7b2d8e", lwd = 0.8 + 2.2 * (arr$freq[r] - thr) / (1 - thr) + 0.4, lty = 1) }
ul <- sort(unique(lg$lag)); legend("bottomleft", legend = c(paste("lag", ul), "contemporaneous, as in the fit", "contemporaneous, reversed in the fit"), col = c(c("#1b6ca8", "#d98a00", "#2a9d8f")[ul], "#b22222", "#7b2d8e"), lwd = 2, cex = 0.75, bty = "n", ncol = 2, inset = c(0.0, -0.01))
dev.off()
cat("lagged links > 50%:\n"); print(lg); cat("contemporaneous arrows > 50%:\n"); print(arr)
