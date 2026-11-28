# Compare our node-wise lasso (current-variable regressions) with huge::huge(method = "mb") on simulated windows.
source("R/gm.R"); source("R/glasso.R"); source("R/screens.R"); suppressMessages(library(huge))
for (cf in list(c("M1", 500), c("R7", 2000), c("K15", 1000))) {
  m <- get_model(cf[1]); k <- nrow(m$A0); p <- length(m$A); set.seed(11); X <- simulate_svar(m, as.integer(cf[2])); G <- window_mat(X, p); S <- cor(G); mm <- ncol(G)
  for (f in c(0.3, 0.1, 0.03)) {
    lmax <- sapply(1:k, function(i) max(abs(S[-i, i]))); lam <- f * max(lmax); dis <- 0; tot <- 0
    h <- suppressWarnings(huge(scale(G), lambda = lam, method = "mb", sym = "none", scr = FALSE, verbose = FALSE)); Ah <- as.matrix(h$path[[1]])
    for (i in 1:k) { idx <- setdiff(1:mm, i); b <- .lasso_cd(S[idx, idx, drop = FALSE], S[idx, i], rep(lam, mm - 1), rep(0, mm - 1))
      a <- numeric(mm); a[idx] <- b != 0; dis <- dis + sum((a != 0) != (Ah[, i] != 0)); tot <- tot + sum(a != 0) }
    cat(sprintf("%s lambda=%.3f: node-wise selections ours %d, disagreements with huge %d\n", cf[1], lam, tot, dis))
  }
}
