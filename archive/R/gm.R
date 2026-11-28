# gm.R -- SVAR models, simulation, cigts port, edge-selection rules, exact truth.
# Port of cigts.m (Reale, v6.1, 2001) as printed in Appendix C of the thesis.
# Base R only.  Window variables are indexed 1..m: current variables 1..k, then lag-1 block, ...

mat <- function(v, nr) matrix(v, nrow = nr, byrow = TRUE)

# ------------------------------------------------------------------ models
model1 <- function() {
  list(name = "M1",
       A0 = mat(c(1, 0, 0,  -1, 1, 0,  1, 0, 1), 3),
       A  = list(mat(c(.9, 0, 0,  0, .6, 0,  0, 0, -.5), 3),
                 mat(c(-.6, 0, 0,  .9, 0, .4,  0, 0, 0), 3)),
       sig2 = c(.09, .04, .025))
}

# Model 1 with sigma_y^2 = 0.4 (as printed in thesis Appendix A; reproduces Table 6.6)
model1b <- function() {
  m <- model1(); m$name <- "M1b"; m$sig2 <- c(.09, .4, .025); m
}

model2 <- function() {
  A0 <- mat(c(1, 0, 0, 0, 0, 0, 0,
              0, 1, 0, 0, 0, 0, 0,
              0, 0, 1, 0, 0, 0, 0,
              -2.73, .38, -3.18, 1, 0, 0, 0,
              -.36, 0, 0, .05, 1, 0, 0,
              1.56, -.47, 0, -.5, -1.93, 1, 0,
              0, 0, 0, 0, 0, 0, 1), 7)
  A1 <- mat(c(.9048, .6, 0, 0, .28, 0, 0,
              -.1898, -.52, -.3998, .07, 0, -.02, 0,
              .02, -.12, -.4, 0, -.08, 0, 0,
              .6398, 0, 0, 0, 0, -.21, 0,
              .3, .02, 0, 0, -.91, 0, .21,
              -2.0098, 0, -.5402, 0, 1.9391, .13, 0,
              .1, 0, 0, .3, 0, 0, -.31), 7)
  A2 <- mat(c(-.2, .012, 0, 0, 0, 0, -.23,
              -.0351, -.0344, -.0834, 0, -.2316, .12, -.05,
              2.6108, -.3983, 1.9175, -.783, -.6948, .36, -.047,
              .3549, 0, .0834, -.13, 0, 0, 0,
              -.15, .1688, -.39, 0, 0, 0, 0,
              1.2555, -.529, 1.749, -.55, 0, 0, 0,
              -.1998, 0, 0, 0, -.05, -.1, 0), 7)
  A3 <- mat(c(-1.0238, .114, -.954, .3, -.28, 0, .63,
              .334, .52, .4, -.09, -.4, 0, 0,
              .0576, .12, .6, 0, -.08, 0, 0,
              -.5679, 0, .2001, -.0101, -.2003, .21, 0,
              -.1128, 0, -.1, -.026, .39, 0, -.21,
              .1874, 0, .5404, 0, -.7, -.13, 0,
              .48, 0, .04, -.325, -.5, 0, .31), 7)
  list(name = "M2", A0 = A0, A = list(A1, A2, A3),
       sig2 = c(.19, .54, .15, .63, .13, .33, .57))
}

# R7: 20 random sparse stable SVAR(3) designs in k = 7 variables (generator = gmsvar::random_svar with parents = 1.5, off1 = 12, off2 = 9, seed 7000 + d).
# Replication r of a cell uses design ((r - 1) mod 20) + 1, so results average over designs and noise.
R7_NDES <- 20L
r7_model <- function(d) random_svar_impl(7, 3, seed = 7000 + d, parents = 1.5, off1 = 12, off2 = 9)
design_set <- function(mname) if (mname == "R7") lapply(seq_len(R7_NDES), r7_model) else list(get_model(mname))
design_idx <- function(ds, r) (r - 1) %% length(ds) + 1

get_model <- function(name) switch(name, M1 = model1(), M1b = model1b(), M2 = model2(), K15 = model15(), R7 = r7_model(1),
                                   stop("unknown model"))


# Model K15: a random sparse, stable SVAR(2) in k = 15 variables, generated once with a fixed seed (the matrices are a function of the seed only).
model15 <- function(seed = 15015) {
  old <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
  set.seed(seed); k <- 15; ord <- sample(k)
  A0 <- diag(k)
  # contemporaneous edges: about 1.3 parents per variable, from variables earlier in a random ordering
  for (r in 2:k) { i <- ord[r]; np <- min(r - 1, rbinom(1, 3, 0.43)); if (np > 0) { j <- ord[sample(r - 1, np)]; A0[i, j] <- -sample(c(-1, 1), np, TRUE) * runif(np, .3, .7) } }
  A1 <- diag(runif(k, .35, .6)); A2 <- matrix(0, k, k)
  off1 <- sample(setdiff(seq_len(k * k), seq(1, k * k, by = k + 1)), 22); A1[off1] <- sample(c(-1, 1), 22, TRUE) * runif(22, .15, .35)
  off2 <- sample(seq_len(k * k), 14); A2[off2] <- sample(c(-1, 1), 14, TRUE) * runif(14, .1, .25)
  m <- list(name = "K15", A0 = A0, A = list(A1, A2), sig2 = runif(k, .5, 1.5))
  repeat {                                        # make it comfortably stationary
    r <- max_modulus_root_inv(m)
    if (r < 0.9) break
    m$A <- lapply(m$A, function(a) a * 0.9)
  }
  if (!is.null(old)) assign(".Random.seed", old, envir = .GlobalEnv)
  m
}

reduced_form <- function(m) {
  A0inv <- solve(m$A0)
  list(Phi = lapply(m$A, function(Ai) A0inv %*% Ai),
       Se = A0inv %*% diag(m$sig2) %*% t(A0inv), A0inv = A0inv)
}

companion <- function(Phi) {
  k <- nrow(Phi[[1]]); p <- length(Phi)
  F <- matrix(0, k * p, k * p)
  F[1:k, ] <- do.call(cbind, Phi)
  if (p > 1) F[(k + 1):(k * p), 1:(k * (p - 1))] <- diag(k * (p - 1))
  F
}

# largest eigenvalue modulus of the companion matrix (< 1  <=>  stationary)
max_modulus_root_inv <- function(m) max(Mod(eigen(companion(reduced_form(m)$Phi), only.values = TRUE)$values))

simulate_svar <- function(m, n, burn = 500, errors = "gaussian", df = 5) {
  rf <- reduced_form(m); k <- nrow(m$A0); p <- length(m$A)
  N <- n + burn
  eps <- if (errors == "t") rt(N * k, df) * sqrt((df - 2) / df) else rnorm(N * k)
  eps <- sweep(matrix(eps, N, k), 2, sqrt(m$sig2), "*")
  e <- eps %*% t(rf$A0inv)
  Phic <- do.call(cbind, rf$Phi)
  X <- matrix(0, N, k); s <- numeric(k * p)
  for (t in seq_len(N)) {
    xn <- as.vector(Phic %*% s) + e[t, ]
    X[t, ] <- xn
    s <- c(xn, s[seq_len(k * (p - 1))])
  }
  X[(burn + 1):N, , drop = FALSE]
}

# ------------------------------------------------------------------ cigts
# window matrix: columns [X_t, X_{t-1}, ..., X_{t-lags}], rows t = lags+1..n
window_mat <- function(X, lags) {
  n <- nrow(X)
  do.call(cbind, lapply(0:lags, function(i) X[(lags + 1 - i):(n - i), , drop = FALSE]))
}

# cigts.m: V = corrcoef(G); W = inv(V); R = -W / (s s');  df = nv - (m-1)
cigts_stats <- function(X, lags) {
  G <- window_mat(X, lags)
  nv <- nrow(G); m <- ncol(G)
  W <- solve(cor(G))
  s <- sqrt(diag(W))
  R <- -W / outer(s, s); diag(R) <- 1
  df <- nv - (m - 1)
  r <- pmax(pmin(R, 1 - 1e-9), -1 + 1e-9)
  tt <- r * sqrt(df) / sqrt(1 - r^2)
  pt_ <- 2 * pt(abs(tt), df, lower.tail = FALSE)
  z <- atanh(r) * sqrt(nv - (m - 2) - 3)
  pz <- 2 * pnorm(abs(z), lower.tail = FALSE)
  list(R = R, df = df, nv = nv, m = m, pt = pt_, pz = pz, t = tt)
}

crit_value <- function(tv, df) tv / sqrt(tv^2 + df)   # eq. (3.4) / cigts.m

# cells (i<j) with at least one current variable (i<=k): excludes the trivial diagonal
scored_mask <- function(k, lags) {
  m <- k * (lags + 1); M <- matrix(FALSE, m, m)
  for (i in 1:k) if (i < m) M[i, (i + 1):m] <- TRUE
  M
}
all_pairs_mask <- function(m) upper.tri(matrix(0, m, m))

# ------------------------------------------------------------ multiplicity
holm_sidak <- function(p) {
  M <- length(p); o <- order(p)
  adj <- cummax(1 - (1 - p[o])^(M - (0:(M - 1))))
  out <- numeric(M); out[o] <- pmin(adj, 1); out
}
bh_adjust <- function(p) {
  M <- length(p); o <- order(p)
  q <- rev(cummin(rev(p[o] * M / seq_len(M))))
  out <- numeric(M); out[o] <- pmin(q, 1); out
}

# Returns an m x m logical (upper-triangular) edge matrix over all window pairs.
select_edges <- function(S, k, lags, method, alpha = 0.05) {
  m <- S$m; U <- all_pairs_mask(m)
  pt_ <- S$pt[U]; pz <- S$pz[U]; M <- sum(U)
  sel <- switch(method,
    "GMTS-ua"    = pt_ < alpha,
    "GMTS-Bonf"  = pt_ < alpha / M,
    "GMTS-BonfS" = pt_ < alpha / sum(scored_mask(k, lags)),
    "GMTS-Sidak" = pt_ < 1 - (1 - alpha)^(1 / M),
    "SIN"        = holm_sidak(pz) < alpha,
    "BH"         = bh_adjust(pt_) < alpha,
    "BIC"        = abs(S$t[U]) > sqrt(log(S$nv)),
    stop("unknown method: ", method))
  E <- matrix(FALSE, m, m); E[U] <- sel; E
}

# ------------------------------------------------- exact population truth
# Population covariance of the window (X_t, ..., X_{t-p}) from the VAR(p) reduced form.
autocov_window <- function(m) {
  rf <- reduced_form(m); k <- nrow(m$A0); p <- length(m$A); K <- k * p
  F <- companion(rf$Phi); Q <- matrix(0, K, K); Q[1:k, 1:k] <- rf$Se
  SS <- matrix(solve(diag(K^2) - kronecker(F, F), as.vector(Q)), K, K)
  G <- vector("list", p + 1)                    # G[[h+1]] = E[X_t X_{t-h}']
  for (h in 0:(p - 1)) G[[h + 1]] <- SS[1:k, (h * k + 1):((h + 1) * k), drop = FALSE]
  G[[p + 1]] <- Reduce(`+`, lapply(1:p, function(i) rf$Phi[[i]] %*% G[[p - i + 1]]))
  gam <- function(h) if (h >= 0) G[[h + 1]] else t(G[[-h + 1]])
  do.call(rbind, lapply(0:p, function(i) do.call(cbind, lapply(0:p, function(j) gam(j - i)))))
}

# Exact zero pattern of window precision entries involving a current variable:
#   Omega_cc = A0' D A0 ; Omega_{c,lag i} = -A0' D A_i  (D = diag(1/sig2))
true_cig <- function(m, tol = 1e-9) {
  k <- nrow(m$A0); p <- length(m$A); mm <- k * (p + 1)
  D <- diag(1 / m$sig2); A0 <- m$A0
  Om <- matrix(0, mm, mm)
  Om[1:k, 1:k] <- t(A0) %*% D %*% A0
  for (i in seq_along(m$A)) {
    blk <- -t(A0) %*% D %*% m$A[[i]]
    idx <- (i * k + 1):((i + 1) * k)
    Om[1:k, idx] <- blk; Om[idx, 1:k] <- t(blk)
  }
  list(T = abs(Om) > tol, Omega = Om)
}

true_partial_corr <- function(m) {
  W <- solve(autocov_window(m)); d <- sqrt(diag(W))
  R <- -W / outer(d, d); diag(R) <- 1; R
}

# ------------------------------------------------------------------ scoring
confusion <- function(E, T, mask) {
  e <- E[mask]; t <- T[mask]
  c(TP = sum(e & t), FP = sum(e & !t), FN = sum(!e & t), TN = sum(!e & !t))
}

# random_svar_impl: identical to the gmsvar package generator (needs max_modulus_root_inv, defined elsewhere in this file)
random_svar_impl <- function(k = 15, p = 2, seed = 15015, parents = 1.3, off1 = round(1.5 * k), off2 = round(k * 0.93), max_root = 0.9) {
  old <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = .GlobalEnv))
  set.seed(seed); ord <- sample(k)
  A0 <- diag(k)
  for (r in 2:k) { i <- ord[r]; np <- min(r - 1, rbinom(1, 3, parents / 3)); if (np > 0) { j <- ord[sample(r - 1, np)]; A0[i, j] <- -sample(c(-1, 1), np, TRUE) * runif(np, .3, .7) } }
  A <- vector("list", p)
  A[[1]] <- diag(runif(k, .35, .6)); offd <- setdiff(seq_len(k * k), seq(1, k * k, by = k + 1))
  idx <- sample(offd, min(off1, length(offd))); A[[1]][idx] <- sample(c(-1, 1), length(idx), TRUE) * runif(length(idx), .15, .35)
  if (p >= 2) for (l in 2:p) { Al <- matrix(0, k, k); idx <- sample(seq_len(k * k), min(off2, k * k)); Al[idx] <- sample(c(-1, 1), length(idx), TRUE) * runif(length(idx), .1, .25); A[[l]] <- Al }
  m <- list(name = sprintf("random k=%d p=%d seed=%d", k, p, seed), A0 = A0, A = A, sig2 = runif(k, .5, 1.5))
  repeat { if (max_modulus_root_inv(m) < max_root) break; m$A <- lapply(m$A, function(a) a * 0.9) }
  m
}

