# real_data_ebic.R -- the application with the extended BIC (gamma = 0.5, the default of gmsvar 0.4.0) next to the BIC fit of the paper.
suppressPackageStartupMessages(library(gmsvar))
X <- as.matrix(read.csv("data/macro_us.csv")); nm <- colnames(X); k <- ncol(X)
for (g in c(0, 0.5)) {
  f <- gmsvar(X, p = 3, ebic_gamma = g); bt <- gmsvar_boot(f, X, B = 2000, block = 8, seed = 2026)
  cat(sprintf("\n===== ebic_gamma = %.1f: %d contemporaneous links, %d lagged links =====\n", g, sum(sapply(f$parents, function(P) sum(P <= k))), sum(sapply(f$parents, function(P) sum(P > k)))))
  for (i in 1:k) for (j in f$parents[[i]]) if (j <= k) cat(sprintf("  %-7s -> %-7s adjacency %.2f, fitted direction %.2f, reverse %.2f\n", nm[j], nm[i], bt$adjacency[i, j], bt$direction[j, i], bt$direction[i, j]))
  lg <- unlist(lapply(bt$lagged, as.vector)); cat(sprintf("  lagged links in > 50%% of resamples: %d\n", sum(lg > 0.5)))
  cat(sprintf("  mean share of fitted arrows kept: %.2f\n", mean(sapply(seq_len(k), function(i) sapply(f$parents[[i]][f$parents[[i]] <= k], function(j) bt$direction[j, i])) |> unlist())))
}
