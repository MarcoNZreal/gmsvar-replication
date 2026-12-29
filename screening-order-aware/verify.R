# Checks functions.R against direct least squares and full enumeration.
# Run from this folder: Rscript --vanilla verify.R
source("functions.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(1)

brute <- function(C, N, k, allowed) {          # one series, lm-free enumeration
  rv <- function(i, P) if (!length(P)) C[i, i] else C[i, i] - sum(C[P, i] * solve(C[P, P], C[P, i]))
  lagsets <- lapply(0:(2^(6 - k) - 1), function(m) ((k + 1):6)[bitwAnd(m, 2^(0:(5 - k))) > 0])
  pr <- combn(k, 2)
  dirs <- expand.grid(rep(list(0:2), ncol(pr)))
  scores <- numeric(0); keys <- character(0)
  for (g in seq_len(nrow(dirs))) {
    pa <- vector("list", k)
    for (e in seq_len(ncol(pr))) {
      if (dirs[g, e] == 1) pa[[pr[2, e]]] <- c(pa[[pr[2, e]]], pr[1, e])
      if (dirs[g, e] == 2) pa[[pr[1, e]]] <- c(pa[[pr[1, e]]], pr[2, e])
    }
    if (k == 3 && all(lengths(pa) == 1)) next   # the two cycles
    f <- lapply(1:k, function(i) {
      P <- lapply(lagsets, function(s) c(pa[[i]], s))
      P <- P[vapply(P, function(s) all(allowed[s, i]), TRUE)]
      list(v = vapply(P, function(s) N * log(rv(i, s)) + length(s) * log(N), 0),
           key = vapply(P, function(s) as.character(bit(s) * (length(s) > 0)), ""))
    })
    s <- f[[1]]$v; key <- f[[1]]$key
    for (i in 2:k) {
      s <- c(outer(s, f[[i]]$v, `+`)); key <- c(outer(key, f[[i]]$key, paste))
    }
    scores <- c(scores, s); keys <- c(keys, key)
  }
  t <- match(paste(model_info(k)$true, collapse = " "), keys)
  c(!is.na(t) && scores[t] < min(scores[-t]), !is.na(t), length(scores))
}

for (k in 2:3) {
  N <- 2000; B <- 40
  C <- simulate_cov(k, 0.15, 0.22, N, B)
  L <- log_resid_var(C)
  S <- screens(L, N, k)
  for (nm in names(S)) {
    fast <- search_recovery(L, S[[nm]], N, model_info(k))
    slow <- t(sapply(1:B, function(s) brute(C[, , s], N, k, S[[nm]][s, , ])))
    stopifnot(all(fast == slow))
  }
  # full-regression statistics from the precision matrix
  for (s in 1:B) {
    R <- -cov2cor(solve(C[, , s])); diag(R) <- 0
    T <- sqrt(N - 6) * abs(R) / sqrt(1 - R^2)
    stopifnot(all((T[, 1:k] > sqrt(log(N))) == S$bic[s, , ]))
  }
  # exact partial correlation against a long simulation
  C <- simulate_cov(k, 0.15, 0.22, 1e6, 1)[, , 1]
  r <- -cov2cor(solve(C))[1, model_info(k)$focal]
  stopifnot(abs(r - rho_focal(k, 0.15, 0.22)) < 0.005)
  cat("Series:", k, " exact search, screens and partial correlation agree\n")
}
if (file.exists("results/simulations.csv")) {
  x <- read.csv("results/simulations.csv")
  t3 <- read.csv("results/table3.csv"); t4 <- read.csv("results/table4.csv")
  stopifnot(all.equal(unlist(t3[3:6], use.names = FALSE), x$bic[x$table == "3"]),
            all.equal(t4$order.10000, x$order[x$table == "4" & x$N == 10000]))
  cat("Tables agree with results/simulations.csv\n")
}
