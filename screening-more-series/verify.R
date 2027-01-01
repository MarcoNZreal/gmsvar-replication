# Checks the compiled search against separate base R code: direct least squares
# with full enumeration of all graphs for three series (one and two lags).
source("functions.R"); load_c(); RNGkind("Mersenne-Twister", "Inversion", "Rejection"); set.seed(1)
brute <- function(C, N, k, al, G, pen = log(N)) {
  q <- nrow(C); nl <- q - k
  rv <- function(i, P) if (!length(P)) C[i, i] else C[i, i] - sum(C[P, i] * solve(C[P, P, drop = FALSE], C[P, i]))
  best <- Inf; cnt <- 0; pr <- combn(k, 2); dirs <- as.matrix(expand.grid(rep(list(0:2), ncol(pr))))
  sets <- lapply(0:(2^nl - 1), function(m) k + which(bitwAnd(m, 2^(0:(nl - 1))) > 0))
  memo <- new.env()
  one <- function(i, pa) {                          # best lag set by enumeration
    key <- paste(i, paste(sort(pa), collapse = ","))
    if (is.null(memo[[key]])) {
      ok <- vapply(sets, function(s) all(al[s, i] == 1), TRUE)
      memo[[key]] <- c(min(vapply(sets[ok], function(s) N * log(rv(i, c(pa, s))) + (length(s) + length(pa)) * pen, 0)), sum(ok))
    }
    memo[[key]]
  }
  for (g in seq_len(nrow(dirs))) {
    A <- matrix(0, k, k)
    for (e in seq_len(ncol(pr))) { if (dirs[g, e] == 1) A[pr[1, e], pr[2, e]] <- 1; if (dirs[g, e] == 2) A[pr[2, e], pr[1, e]] <- 1 }
    if (any(diag(A %*% A %*% A) > 0) || any(A & !al[1:k, 1:k])) next
    z <- sapply(1:k, function(i) one(i, which(A[, i] == 1)))
    best <- min(best, sum(z[1, ])); cnt <- cnt + prod(z[2, ])
  }
  bt <- sum(sapply(1:k, function(i) { P <- which(G[, i] == 1); N * log(rv(i, P)) + length(P) * pen }))
  c(all(al[G == 1] == 1) && abs(best - bt) < 1e-6, all(al[G == 1] == 1), log10(cnt))
}
rscreen <- function(C, N, k, type, cut) {           # via normal equations
  q <- nrow(C); al <- matrix(0, q, k)
  for (i in 1:k) { o <- setdiff(1:k, i)
    for (b in 0:(2^(k - 1) - 1)) { P <- c(o[bitwAnd(b, 2^(0:(k - 2))) > 0], (k + 1):q)
      if (type == 1 && length(P) < q - 1) next
      V <- solve(C[P, P]); be <- drop(V %*% C[P, i]); s <- C[i, i] - sum(be * C[P, i])
      hit <- P[abs(be / sqrt(s * diag(V) / (N - length(P) - 1))) > cut]
      al[hit, i] <- 1; h <- hit[hit <= k]; al[i, h] <- 1 } }
  al }
for (pp in 1:2) { R <- if (pp == 1) 60 else 15
  for (N in c(200, 1000)) for (r in 1:R) {
    m <- random_model(3); C <- sample_cov(m, N); G <- m$G
    if (pp == 1) { C <- C[1:6, 1:6]; G <- G[1:6, ] }   # drop lag 2: any graph will do for the check
    q <- nrow(C); cf <- qt(.975, N - q)
    x <- .Call("analyse", C, as.double(N), 3L, matrix(as.integer(G), ncol = 3), cf, rep(TRUE, 6))
    al <- list(1 - rbind(diag(3), matrix(0, q - 3, 3)), rscreen(C, N, 3, 1, sqrt(log(N))), rscreen(C, N, 3, 2, sqrt(log(N))), rscreen(C, N, 3, 1, cf))
    al <- al[c(1:4, 1, 3)]; pen <- log(N) + c(0, 0, 0, 0, 1, 1) * log(q - 1)
    for (j in 1:6) stopifnot(isTRUE(all.equal(unname(x[c(1, 2, 4), j]), as.numeric(brute(C, N, 3, al[[j]], G, pen[j])), tolerance = 1e-8)))
  }
  cat(pp, "lag(s): search, screens and counts agree with enumeration\n") }
# population covariance against one long series; stationarity of the model
for (k in c(3, 6)) { m <- random_model(k); stopifnot(max(abs(sample_cov(m, 1e6) - window_cov(m))) < 0.05 * max(window_cov(m))) }
cat("Population covariance agrees with simulation\n")
