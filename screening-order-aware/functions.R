# Functions for the simulations. Base R only.
# Two models are used, each with a window of six variables.
#   k = 2, two lags:  X, Y, X1, Y1, X2, Y2          (model 2 of the paper)
#   k = 3, one lag:   X, Y, Z, X1, Y1, Z1           (model 4 of the paper)
# A set of variables is a bit mask from 0 to 63: variable j adds 2^(j-1).

bit <- function(j) sum(2^(j - 1))
masks <- 0:63
has <- outer(masks, 1:6, function(m, j) (m %/% 2^(j - 1)) %% 2 == 1)

model_info <- function(k) {
  if (k == 2) list(k = 2, true = c(bit(3:5), bit(c(1, 4))), focal = 4,
                   orders = list(1:2, 2:1))
  else list(k = 3, true = c(bit(4:6), bit(c(1, 5)), bit(6)), focal = 5,
            orders = list(1:3, c(1,3,2), c(2,1,3), c(2,3,1), c(3,1,2), 3:1))
}

# Exact partial correlation of X(t) and Y(t-1) given the rest of the window.
rho_focal <- function(k, a, b, r = 0.5) {
  if (k == 2) {
    A <- rbind(c(a, a, a, 0), c(a, a + b, a, 0), c(1, 0, 0, 0), c(0, 1, 0, 0))
    G <- rbind(c(1, 0), c(1, 1), 0, 0)
  } else {
    A <- rbind(c(a, a, a), c(a, a + b, a), c(0, 0, r))
    G <- rbind(c(1, 0, 0), c(1, 1, 0), c(0, 0, 1))
  }
  n <- nrow(A)
  S <- matrix(solve(diag(n^2) - kronecker(A, A), c(G %*% t(G))), n)
  J <- rbind(A[1:k, , drop = FALSE], diag(n))
  W <- J %*% S %*% t(J)
  W[1:k, 1:k] <- W[1:k, 1:k] + (G %*% t(G))[1:k, 1:k]
  P <- solve(W)
  e <- model_info(k)$focal
  -P[1, e] / sqrt(P[1, 1] * P[e, e])
}

# Gap b - a > 0 for which sqrt(N)|rho| = sqrt(log N) + d.
gap_for <- function(k, a, N, d)
  uniroot(function(g) sqrt(N) * abs(rho_focal(k, a, a + g)) - sqrt(log(N)) - d,
          c(1e-8, 0.19), tol = 1e-12)$root

# Simulate B independent series and return their window covariances (divisor N)
# as a 6 x 6 x B array. Responses start at time 201. Centring allows for
# intercepts.
simulate_cov <- function(k, a, b, N, B, r = 0.5) {
  n <- N + 200
  X <- matrix(rnorm(n * B), B, n)            # one series per row
  Y <- matrix(rnorm(n * B), B, n)
  if (k == 3) Z <- matrix(rnorm(n * B), B, n)
  for (t in 3:n) {
    y1 <- Y[, t - 1]
    if (k == 2) X[, t] <- X[, t] + a * (X[, t - 1] + X[, t - 2] + y1)
    else {
      X[, t] <- X[, t] + a * (X[, t - 1] + Z[, t - 1] + y1)
      Z[, t] <- Z[, t] + r * Z[, t - 1]
    }
    Y[, t] <- Y[, t] + X[, t] + b * y1
  }
  now <- 201:n
  C <- array(0, c(6, 6, B))
  for (s in seq_len(B)) {
    W <- if (k == 2) cbind(X[s, now], Y[s, now], X[s, now - 1], Y[s, now - 1],
                           X[s, now - 2], Y[s, now - 2])
         else cbind(X[s, now], Y[s, now], Z[s, now], X[s, now - 1],
                    Y[s, now - 1], Z[s, now - 1])
    C[, , s] <- crossprod(W) / N - tcrossprod(colMeans(W))
  }
  C
}

# log residual variance of each variable given each set of the others.
# Result: B x 64 x 6 array, NA where the response belongs to the set.
log_resid_var <- function(C) {
  B <- dim(C)[3]
  out <- array(NA_real_, c(B, 64, 6))
  visit <- function(M, set, from) {           # M: list of partial covariances
    for (i in 1:6) if (!has[set + 1, i]) out[, set + 1, i] <<- log(M[[i, i]])
    if (from <= 6) for (j in from:6) {
      Q <- M
      for (u in 1:6) for (v in u:6) {
        Q[[u, v]] <- M[[u, v]] - M[[min(u, j), max(u, j)]] *
          M[[min(v, j), max(v, j)]] / M[[j, j]]
      }
      visit(Q, set + 2^(j - 1), j + 1)
    }
  }
  M <- matrix(vector("list", 36), 6, 6)
  for (u in 1:6) for (v in u:6) M[[u, v]] <- C[u, v, ]
  visit(M, 0, 1)
  out
}

# Links retained by the two screens, as B x 6 logical matrices per response.
# The BIC screen uses only the full regressions. The order-aware screen uses
# every subset P of the other current variables together with all the lags.
screens <- function(L, N, k) {
  B <- dim(L)[1]
  lags <- (k + 1):6
  cut <- sqrt(log(N))
  none <- array(FALSE, c(B, 6, k))
  bic <- order <- none
  for (i in 1:k) for (P in which(rowSums(has[, lags, drop = FALSE]) == length(lags) &
                                 !has[, i]) - 1) {
    members <- which(has[P + 1, ])
    full <- length(members) == 5
    for (j in members) {
      # |T| from the ratio of residual sums of squares, intercept included
      T <- sqrt((N - length(members) - 1) *
                (exp(L[, P - 2^(j - 1) + 1, i] - L[, P + 1, i]) - 1))
      keep <- T > cut
      order[, j, i] <- order[, j, i] | keep
      if (j <= k) order[, i, j] <- order[, i, j] | keep
      if (full) {
        bic[, j, i] <- bic[, j, i] | keep
        if (j <= k) bic[, i, j] <- bic[, i, j] | keep
      }
    }
  }
  all <- array(TRUE, c(B, 6, k))
  for (i in 1:k) all[, i, i] <- FALSE
  list(none = all, bic = bic, order = order)
}

# Exact BIC search over all admissible structures. For each order of the
# current variables the best parent set can be found for each response in turn.
# Recovery means that the true structure scores strictly below all others.
search_recovery <- function(L, allowed, N, info) {
  B <- dim(L)[1]
  k <- info$k
  size <- rowSums(has)
  score <- lapply(1:k, function(i) {
    s <- N * L[, , i] + rep(size * log(N), each = B)
    s[is.na(s)] <- Inf
    for (j in 1:6) s[!allowed[, j, i], has[, j]] <- Inf
    s
  })
  truth <- Reduce(`+`, lapply(1:k, function(i) score[[i]][, info$true[i] + 1]))
  win <- is.finite(truth)
  retained <- win
  for (o in info$orders) {
    total <- 0
    same <- TRUE
    for (q in seq_along(o)) {
      later <- o[-seq_len(q - 1)]
      if (q == 1) later <- o
      s <- score[[o[q]]]
      s[, rowSums(has[, later, drop = FALSE]) > 0] <- Inf
      best <- max.col(-s, ties.method = "first")
      total <- total + s[cbind(seq_len(B), best)]
      same <- same & best == info$true[o[q]] + 1
    }
    win <- win & (same | total > truth)
  }
  # number of admissible acyclic structures
  lag <- 0
  for (i in 1:k) lag <- lag + rowSums(allowed[, (k + 1):6, i])
  e <- 0
  for (i in 2:k) for (j in 1:(i - 1)) e <- e + allowed[, j, i]
  dags <- 3^e - ifelse(k == 3 & e == 3, 2, 0)   # two cyclic orientations
  cbind(recovery = win, retained = retained, candidates = dags * 2^lag)
}

# One simulation setting: R series in batches.
run_cell <- function(k, a, gap, N, R, batch) {
  stopifnot(R %% batch == 0)
  info <- model_info(k)
  total <- 0
  for (b in seq_len(R / batch)) {
    L <- log_resid_var(simulate_cov(k, a, a + gap, N, batch))
    S <- screens(L, N, k)
    x <- lapply(S, function(A) search_recovery(L, A, N, info))
    total <- total + c(none = sum(x$none[, 1]), bic = sum(x$bic[, 1]),
      order = sum(x$order[, 1]), bic.retained = sum(x$bic[, 2]),
      order.retained = sum(x$order[, 2]), none.candidates = sum(x$none[, 3]),
      bic.candidates = sum(x$bic[, 3]), order.candidates = sum(x$order[, 3]))
  }
  c(series = k, a = a, gap = gap, N = N, replications = R, total / R)
}
