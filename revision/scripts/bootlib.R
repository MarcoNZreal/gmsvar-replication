# bootlib.R -- helpers for bootstrap checks (review response). Uses gmsvar 0.4.2 internals.
suppressPackageStartupMessages(library(gmsvar))
# full search over orderings on a given window matrix G (rows = window observations); copy of gmsvar:::learn_dag
fit_window <- function(G, k, gamma = 0.5) {
  nv <- nrow(G); m <- ncol(G); pen <- log(nv) + 2 * gamma * log(max(m - 1, 1))
  Sg <- cov(G) * (nv - 1) / nv; lagged <- if (m > k) (k + 1):m else integer(0)
  memo <- new.env(hash = TRUE)
  score <- function(i, allowed) { cand <- c(allowed, lagged); cand <- cand[cand != i]
    key <- paste0(i, ":", paste(cand, collapse = ",")); v <- memo[[key]]
    if (is.null(v)) { v <- gmsvar:::fast_best_parents(Sg, i, cand, nv, pen); memo[[key]] <- v }; v }
  full <- bitwShiftL(1L, k) - 1L; bs <- numeric(full + 1); bi <- integer(full + 1); bp <- vector("list", full + 1)
  for (U in seq_len(full)) { members <- which(bitwAnd(U, bitwShiftL(1L, 0:(k - 1))) > 0); bsc <- Inf; bbi <- NA_integer_; bbp <- NULL
    for (i in members) { prev <- bitwAnd(U, bitwNot(bitwShiftL(1L, i - 1L))); allowed <- which(bitwAnd(prev, bitwShiftL(1L, 0:(k - 1))) > 0)
      sc <- score(i, allowed); tot <- bs[prev + 1] + sc$score; if (tot < bsc - 1e-12) { bsc <- tot; bbi <- i; bbp <- sc$par } }
    bs[U + 1] <- bsc; bi[U + 1] <- bbi; bp[[U + 1]] <- bbp }
  parents <- vector("list", k); U <- full
  while (U > 0) { i <- bi[U + 1]; parents[[i]] <- bp[[U + 1]]; U <- bitwAnd(U, bitwNot(bitwShiftL(1L, i - 1L))) }
  list(parents = parents, compelled = gmsvar:::cpdag_cc(parents, k, m))
}
adjmat <- function(par, k) { A <- matrix(FALSE, k, k); for (i in seq_len(k)) for (j in par[[i]]) if (j <= k) A[i, j] <- A[j, i] <- TRUE; A }
blocks <- function(n, b) { st <- sample.int(n - b + 1, ceiling(n / b), replace = TRUE); unlist(lapply(st, function(s) s:(s + b - 1)))[seq_len(n)] }
# scheme "raw": blocks of raw rows, then windows (package gmsvar_boot); "win": blocks of window rows
boot_freq <- function(X, p, B, b, scheme, gamma = 0.5) {
  X <- scale(as.matrix(X), scale = FALSE); k <- ncol(X); n <- nrow(X); G0 <- window_matrix(X, p); N <- nrow(G0)
  adj <- matrix(0, k, k); dir <- matrix(0, k, k)
  for (r in seq_len(B)) {
    G <- if (scheme == "raw") window_matrix(X[blocks(n, b), , drop = FALSE], p) else G0[blocks(N, b), , drop = FALSE]
    f <- fit_window(G, k, gamma); adj <- adj + adjmat(f$parents, k); dir <- dir + f$compelled }
  list(adjacency = adj / B, direction = dir / B)
}
