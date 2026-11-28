# real_data_split.R -- the application on two subsamples split at the Great Moderation (1959Q2-1983Q4, 1984Q1-2009Q3), extended BIC (gmsvar 0.4.0 default).
suppressPackageStartupMessages(library(gmsvar))
X <- as.matrix(read.csv("data/macro_us.csv")); nm <- colnames(X); k <- ncol(X)
parts <- list(full = 1:202, early = 1:99, late = 100:202)    # row 1 = 1959Q2, row 100 = 1984Q1
edges <- function(f) { s <- NULL; for (i in 1:k) for (j in f$parents[[i]]) if (j <= k) s <- c(s, paste(nm[j], "->", nm[i])); s }
out <- list(); rows <- NULL
for (nmp in names(parts)) { Y <- X[parts[[nmp]], ]
  o <- var_order(Y, 4); for (p in unique(c(3, o$AIC))) {
    f <- gmsvar(Y, p = p); bt <- gmsvar_boot(f, Y, B = 2000, block = 8, seed = 2026)
    cat(sprintf("\n===== %s (N = %d), p = %d (AIC order %d): %d contemporaneous, %d lagged links =====\n", nmp, nrow(Y), p, o$AIC, length(edges(f)), sum(sapply(f$parents, function(P) sum(P > k)))))
    for (i in 1:k) for (j in f$parents[[i]]) if (j <= k) { r <- data.frame(part = nmp, p = p, from = nm[j], to = nm[i], coef = f$svar$B0[i, j], adjacency = bt$adjacency[i, j], fitted_dir = bt$direction[j, i], reversed = bt$direction[i, j])
      rows <- rbind(rows, r); cat(sprintf("  %-7s -> %-7s adjacency %.2f, fitted direction %.2f, reversed %.2f\n", nm[j], nm[i], r$adjacency, r$fitted_dir, r$reversed)) }
    cat("  innovation s.d.:", paste(sprintf("%s %.2f", nm, sqrt(f$svar$sig2)), collapse = ", "), "\n")
    cat(sprintf("  mean share of resamples keeping each fitted arrow: %.2f\n", mean(rows$fitted_dir[rows$part == nmp & rows$p == p]))) } }
write.csv(rows, "results/real_split.csv", row.names = FALSE)
