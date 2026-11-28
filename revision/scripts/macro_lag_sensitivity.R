# macro_lag_sensitivity.R -- for each contemporaneous arrow of the macro fit, add one absent lag-to-current edge at a time to the fitted DAG
# (contemporaneous directions kept), recompute the window equivalence class and record whether the arrow stays compelled.
suppressPackageStartupMessages(library(gmsvar)); stopifnot(packageVersion("gmsvar") == "0.5.0")
M <- as.matrix(read.csv("../archive/data/macro_us.csv")); f <- gmsvar(M, p = 3); k <- ncol(M); p <- 3; m <- k * (p + 1); par <- f$parents
nm <- colnames(M); lab <- function(v) if (v <= k) nm[v] else sprintf("%s(t-%d)", nm[(v - 1) %% k + 1], (v - 1) %/% k)
d0 <- gmsvar:::cpdag_cc(par, k, m); arrows <- which(d0, arr.ind = TRUE)            # d0[a, b]: a -> b compelled
stopifnot(all(sapply(1:m, function(v) lab(v)) == sapply(1:m, lab)))
cat("check labels:", lab(k + 1), lab(2 * k + 3), "\n"); print(lapply(par, function(P) sapply(P, lab)))
res <- NULL
for (i in 1:k) for (v in (k + 1):m) if (!(v %in% par[[i]])) { q <- par; q[[i]] <- c(q[[i]], v); d1 <- gmsvar:::cpdag_cc(q, k, m)
  for (r in seq_len(nrow(arrows))) { a <- arrows[r, 1]; b <- arrows[r, 2]
    res <- rbind(res, data.frame(arrow = paste(nm[a], "->", nm[b]), added = paste(lab(v), "->", nm[i]), compelled = d1[a, b], reversed_compelled = d1[b, a])) } }
write.csv(res, "results/macrosens/macro_lag_sensitivity.csv", row.names = FALSE)
cat("absent lag-to-current cells tested:", length(unique(res$added)), "\n")
for (a in unique(res$arrow)) { x <- res[res$arrow == a, ]; cat("\n", a, ": made reversible by", sum(!x$compelled & !x$reversed_compelled), "of", nrow(x), "single additions\n"); print(x$added[!x$compelled]) }
