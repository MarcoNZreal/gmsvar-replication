# per-arrow frequencies at n = 202 (variant A) in the simulation from the fitted macro SVAR -> results/real_sim_arrows.csv
suppressPackageStartupMessages({library(gmsvar); library(parallel)})
X <- as.matrix(read.csv("data/macro_us.csv")); k <- ncol(X); nm <- colnames(X); f0 <- gmsvar(X, p = 3); m <- f0$svar; C0 <- f0$compelled
R <- 200L
res <- mclapply(seq_len(R), function(r) { set.seed(930000 + r); Y <- simulate_svar(m, 202); f <- gmsvar(Y, p = 3)
  adj <- (f$compelled | t(f$compelled)); P <- f$parents
  adjc <- matrix(FALSE, k, k); for (i in 1:k) for (j in P[[i]]) if (j <= k) adjc[i, j] <- adjc[j, i] <- TRUE
  list(cc = f$compelled, adj = adjc) }, mc.cores = 2)
idx <- which(C0, arr.ind = TRUE)
out <- data.frame(from = nm[idx[, 1]], to = nm[idx[, 2]],
  adjacent = apply(idx, 1, function(z) mean(sapply(res, function(o) o$adj[z[1], z[2]]))),
  identified_correct = apply(idx, 1, function(z) mean(sapply(res, function(o) o$cc[z[1], z[2]]))),
  identified_reversed = apply(idx, 1, function(z) mean(sapply(res, function(o) o$cc[z[2], z[1]]))))
write.csv(out, "results/real_sim_arrows.csv", row.names = FALSE); print(out, digits = 2)
