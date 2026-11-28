# boot_calib.R -- the same bootstrap applied to series simulated from the fitted macro SVAR (constant structure, n = 202),
# and a split-sample calibration (halves 1:99, 100:202).  Usage: Rscript boot_calib.R [R=80] [B=100] [cores=2]
source("scripts/bootlib.R"); library(parallel)
a <- commandArgs(TRUE); R <- as.integer(a[1]); B <- as.integer(a[2]); cores <- as.integer(a[3])
X <- as.matrix(read.csv("../archive/data/macro_us.csv")); k <- ncol(X); nm <- colnames(X); p <- 3
tf <- gmsvar(X, p = p); m <- tf$svar; idx <- which(tf$compelled, arr.ind = TRUE); At <- adjmat(tf$parents, k)
lab <- paste(nm[idx[, 1]], nm[idx[, 2]], sep = "->")
one <- function(r) { set.seed(920000 + r); Y <- simulate_svar(m, 202); f <- fit_window(window_matrix(scale(Y, scale = FALSE), p), k)
  own <- which(f$compelled, arr.ind = TRUE); out <- NULL
  for (sch in c("raw", "win")) { set.seed(930000 + r); bt <- boot_freq(Y, p, B, 8, sch)
    out <- rbind(out, data.frame(rep = r, scheme = sch, arrow = lab, fit_right = f$compelled[idx], adjacency = bt$adjacency[idx], freq_true_dir = bt$direction[idx],
                                 own_mean = if (nrow(own)) mean(bt$direction[own]) else NA, own_n = nrow(own))) }
  out }
res <- do.call(rbind, mclapply(seq_len(R), one, mc.cores = cores, mc.preschedule = FALSE))
write.csv(res, "results/boot_calib.csv", row.names = FALSE)
