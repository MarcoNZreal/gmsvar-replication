# Random sparse SVAR(2) models and one replication. Base R plus search.c.
p <- 2
# Structural graph G (q x k: predictor by response) and coefficients Theta.
random_model <- function(k) {
  q <- k * (p + 1)
  repeat {
    Th <- matrix(0, q, k)
    o <- sample(k)
    draw <- function(n) sample(c(-1, 1), n, TRUE) * runif(n, 0.2, 0.6)
    for (i in 2:k) for (j in 1:(i - 1)) if (runif(1) < 0.4) Th[o[j], o[i]] <- draw(1)
    for (i in 1:k) {
      lag <- runif(k * p) < 0.15
      lag[i] <- TRUE                               # own first lag always present
      Th[k + which(lag), i] <- draw(sum(lag))
    }
    J <- solve(diag(k) - t(Th[1:k, ]))             # x = J (A W + e), unit variances
    A <- J %*% t(Th[-(1:k), ])
    F <- rbind(A, cbind(diag(k), matrix(0, k, k)))
    if (max(Mod(eigen(F, only.values = TRUE)$values)) < 0.95) break
  }
  list(k = k, Theta = Th, G = (Th != 0) + 0L, J = J, A = A, F = F)
}
# Population covariance matrix of the window, by doubling.
window_cov <- function(m) {
  k <- m$k; n <- nrow(m$F)
  Q <- matrix(0, n, n); Q[1:k, 1:k] <- tcrossprod(m$J)
  S <- Q; F <- m$F
  for (r in 1:30) { S <- S + F %*% S %*% t(F); F <- F %*% F }
  H <- rbind(m$A, diag(n)); W <- H %*% S %*% t(H)
  W[1:k, 1:k] <- W[1:k, 1:k] + tcrossprod(m$J)
  (W + t(W)) / 2
}
# Smallest |partial correlation| among true links, given the whole window.
min_rho <- function(m) {
  P <- -cov2cor(solve(window_cov(m)))[, 1:m$k]
  min(abs(P[m$G == 1]))
}
sample_cov <- function(m, N) {
  k <- m$k; n <- N + 200 + p
  x <- .Call("recurse", m$J %*% matrix(rnorm(k * n), k), m$A)
  now <- (n - N + 1):n
  W <- t(do.call(rbind, lapply(0:p, function(l) x[, now - l, drop = FALSE])))
  crossprod(W) / N - tcrossprod(colMeans(W))
}
METHODS <- c("none", "bic", "order", "fixed", "none.ext", "order.ext")
FIELDS <- c("recovery", "retained", "kept", "log10cand", "missed", "extra",
            "t.screen", "t.search", "regressions")
replicate_one <- function(k, N, which = rep(TRUE, 6)) {
  m <- random_model(k)
  C <- sample_cov(m, N)
  r <- .Call("analyse", C, as.double(N), k, matrix(as.integer(m$G), ncol = k),
             qt(0.975, N - k * (p + 1)), which)
  data.frame(k = k, N = N, method = METHODS, links = sum(m$G), rho.min = min_rho(m),
             setNames(as.data.frame(t(r)), FIELDS))[which, ]
}
load_c <- function() {
  lib <- paste0("search", .Platform$dynlib.ext)
  if (!file.exists(lib)) system2(file.path(R.home("bin"), "R"), c("CMD", "SHLIB", "search.c"))
  dyn.load(lib)
}
