# boot_calib050.R -- gmsvar 0.5.0: window bootstrap (gmsvar_boot default) on the macro data with many resamples, and the same bootstrap
# (B = 200, blocks of 8) on series simulated from the fitted SVAR(3) (constant structure, n = 202).  Usage: Rscript boot_calib050.R [R=100] [cores=2]
suppressPackageStartupMessages({library(gmsvar); library(parallel)}); a <- commandArgs(TRUE); R <- if (length(a)) as.integer(a[1]) else 100L; cores <- if (length(a) > 1) as.integer(a[2]) else 2L
X <- as.matrix(read.csv("../archive/data/macro_us.csv")); nm <- colnames(X); f0 <- gmsvar(X, p = 3); m <- f0$svar; idx <- which(f0$compelled, arr.ind = TRUE); lab <- paste(nm[idx[, 1]], nm[idx[, 2]], sep = "->")
b0 <- gmsvar_boot(f0, X, B = 2000, block = 8, seed = 2026); ref <- data.frame(arrow = lab, identified_by = svar_edges(f0)$identified_by[match(lab, with(svar_edges(f0), paste(from, to, sep = "->")))], adjacency = b0$adjacency[idx], arrow_freq = b0$direction[idx], reversed = b0$direction[idx[, 2:1]])
write.csv(ref, "results/boot050_data_B2000.csv", row.names = FALSE); print(ref, digits = 3)
one <- function(r) { set.seed(920000 + r); Y <- simulate_svar(m, 202); f <- gmsvar(Y, p = 3); b <- gmsvar_boot(f, Y, B = 200, block = 8, seed = 930000 + r); own <- which(f$compelled, arr.ind = TRUE)
  data.frame(rep = r, arrow = lab, fit_right = f$compelled[idx], adjacency = b$adjacency[idx], freq_true_dir = b$direction[idx], own_mean = if (nrow(own)) mean(b$direction[own]) else NA, own_n = nrow(own)) }
res <- do.call(rbind, mclapply(seq_len(R), one, mc.cores = cores, mc.preschedule = FALSE)); write.csv(res, "results/boot050_calib.csv", row.names = FALSE)
