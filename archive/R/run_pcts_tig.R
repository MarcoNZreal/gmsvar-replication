# run_pcts_tig.R -- PC-ts (alpha = 0.01) on the series used for the external-package checks (tig/), M1 n=500 (20 series), R7 n=500/2000 (20), K15 n=1000 (10).
suppressPackageStartupMessages(library(gmsvar))
cfg <- list(list("M1", 3, 2, 500, 20), list("R7", 7, 3, 500, 20), list("R7", 7, 3, 2000, 20), list("K15", 15, 2, 1000, 10))
for (C in cfg) { mdl <- C[[1]]; k <- C[[2]]; p <- C[[3]]; n <- C[[4]]; m <- k * (p + 1); e <- numeric(0)
  for (r in seq_len(C[[5]])) { T <- as.matrix(read.table(if (mdl == "R7") sprintf("tig/truth_R7_%d.txt", r) else sprintf("tig/truth_%s.txt", mdl)))
    cells <- which(upper.tri(T), arr.ind = TRUE); cells <- cells[cells[, 1] <= k | cells[, 2] <= k, , drop = FALSE]
    X <- matrix(scan(sprintf("tig/%s_n%d_r%d.txt", mdl, n, r), quiet = TRUE), n, k, byrow = TRUE); f <- dag_pcts(X, p, 0.01)
    A <- matrix(FALSE, m, m); for (i in 1:k) for (j in f$parents[[i]]) A[i, j] <- A[j, i] <- TRUE; e <- c(e, sum(A[cells] != (T[cells] != 0))) }
  cat(sprintf("%s n=%d reps=%d PC-ts(.01) skel_err=%.2f\n", mdl, n, C[[5]], mean(e))) }
