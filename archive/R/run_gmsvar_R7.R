# our unscreened BIC search (gmsvar) on the same R7 series as the external-package checks
# (screen = "none" and ebic_gamma = 0 are set explicitly: the defaults of gmsvar() changed in version 0.4.0)
suppressPackageStartupMessages(library(gmsvar))
k <- 7; p <- 3; m <- 28
for (n in c(500, 2000)) { e <- numeric(0)
  for (r in 1:20) { T <- as.matrix(read.table(sprintf("tig/truth_R7_%d.txt", r))); cells <- which(upper.tri(T), arr.ind = TRUE); cells <- cells[cells[, 1] <= k | cells[, 2] <= k, , drop = FALSE]
    X <- matrix(scan(sprintf("tig/R7_n%d_r%d.txt", n, r), quiet = TRUE), n, k, byrow = TRUE); f <- gmsvar(X, p = p, screen = "none", ebic_gamma = 0)
    A <- matrix(FALSE, m, m); for (i in 1:k) for (j in f$parents[[i]]) A[i, j] <- A[j, i] <- TRUE; e <- c(e, sum(A[cells] != (T[cells] != 0))) }
  cat(sprintf("R7 n=%d reps=20 gmsvar unscreened skel_err=%.2f\n", n, mean(e))) }
