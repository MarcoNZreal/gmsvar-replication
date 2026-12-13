# screening_exhaustive.R -- paired check of Proposition 3(c) with the exact BIC minimiser (screening paper).
# For each replication the global BIC minimiser is computed by exhaustive search over all orderings of the
# current variables and all parent subsets (feasible for k <= 3, p <= 2), without a screen and after each screen
# on the same series. Recorded per screen: R (unscreened recovery), R_E (screened recovery), L_E (the screen
# drops a true structural link). Models: Model 1 (svar_example()) and the two-series cancellation example C.
# Usage (from revision/):  R_LIBS=<lib with gmsvar 0.5.2> Rscript scripts/screening_exhaustive.R [cores]
suppressPackageStartupMessages({library(gmsvar); library(parallel)}); stopifnot(packageVersion("gmsvar") >= "0.5.2")
a <- commandArgs(TRUE); cores <- if (length(a)) as.integer(a[1]) else 2L
out <- "results/screening_exhaustive"; dir.create(out, showWarnings = FALSE, recursive = TRUE)

# cancellation example: X_t = a(X_{t-1} + X_{t-2} + Y_{t-1}) + e_t,  Y_t = X_t + a Y_{t-1} + h_t
model_C <- function(a = 0.1) list(name = "C", A0 = matrix(c(1, -1, 0, 1), 2), A = list(matrix(c(a, 0, a, a), 2), matrix(c(a, 0, 0, 0), 2)), sig2 = c(1, 1))

companion_cov <- function(mo) { k <- nrow(mo$A0); p <- length(mo$A); m <- k * (p + 1); A0i <- solve(mo$A0)
  Phi <- c(lapply(mo$A, function(A) A0i %*% A), list(matrix(0, k, k))); F <- matrix(0, m, m); F[1:k, ] <- do.call(cbind, Phi); F[(k + 1):m, 1:(m - k)] <- diag(m - k)
  Q <- matrix(0, m, m); Q[1:k, 1:k] <- A0i %*% diag(mo$sig2) %*% t(A0i)
  list(V = matrix(solve(diag(m^2) - kronecker(F, F), c(Q)), m, m), rho = max(Mod(eigen(F[1:(k * p), 1:(k * p)])$values))) }
true_cig <- function(mo) { pc <- -cov2cor(solve(companion_cov(mo)$V)); abs(pc) > 1e-8 }

# exact BIC minimiser over orderings and parent subsets; E = symmetric logical m x m screen (NULL = none)
best_subset <- function(S, i, cand, N) {
  best <- list(sc = N * log(S[i, i]), P = integer(0)); q <- length(cand); if (q == 0) return(best)
  for (b in 1:(2^q - 1)) { P <- cand[bitwAnd(b, 2^(0:(q - 1))) > 0]
    s2 <- S[i, i] - drop(S[i, P, drop = FALSE] %*% solve(S[P, P, drop = FALSE], S[P, i, drop = FALSE]))
    sc <- N * log(s2) + length(P) * log(N); if (sc < best$sc) best <- list(sc = sc, P = P) }
  best }
perms <- function(v) if (length(v) <= 1) list(v) else do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(r) c(v[i], r))))
exact_bic <- function(W, k, E = NULL) {
  N <- nrow(W); m <- ncol(W); S <- crossprod(scale(W, scale = FALSE)) / N; memo <- list(); lag <- if (m > k) (k + 1):m else integer(0)
  best <- NULL
  for (o in perms(1:k)) { tot <- 0; par <- vector("list", k)
    for (pos in seq_along(o)) { i <- o[pos]; cand <- c(o[seq_len(pos - 1)], lag); if (!is.null(E)) cand <- cand[E[i, cand]]; cand <- sort(cand)
      key <- paste(i, paste(cand, collapse = ",")); v <- memo[[key]]; if (is.null(v)) { v <- best_subset(S, i, cand, N); memo[[key]] <- v }
      tot <- tot + v$sc; par[[i]] <- v$P }
    if (is.null(best) || tot < best$sc) best <- list(sc = tot, parents = par) }
  best$parents }

# equivalence under the time ordering: lagged vertices mutually adjacent; same skeleton and same v-structures
adjm <- function(par, k, m) { A <- matrix(FALSE, m, m); for (i in 1:k) { A[i, par[[i]]] <- TRUE; A[par[[i]], i] <- TRUE }
  if (m > k) A[(k + 1):m, (k + 1):m] <- TRUE; diag(A) <- FALSE; A }
vstruct <- function(par, A) { v <- character(0)
  for (c in seq_along(par)) { P <- sort(par[[c]]); if (length(P) >= 2) for (x in 1:(length(P) - 1)) for (y in (x + 1):length(P))
    if (!A[P[x], P[y]]) v <- c(v, paste(P[x], P[y], c)) }
  sort(v) }
equiv <- function(p1, p2, k, m) { A1 <- adjm(p1, k, m); A2 <- adjm(p2, k, m); identical(A1, A2) && identical(vstruct(p1, A1), vstruct(p2, A2)) }
loses <- function(E, tp) any(unlist(lapply(seq_along(tp), function(i) !E[i, tp[[i]]])))

run_model <- function(mo, ns, R, seed0) {
  k <- nrow(mo$A0); p <- length(mo$A); m <- k * (p + 1); tp <- true_parent_sets(mo); Ct <- true_cig(mo)
  plan <- expand.grid(n = ns, chunk = 1:4)
  one <- function(j) { pl <- plan[j, ]; set.seed(seed0 + 100 * j); rows <- NULL
    for (r in seq_len(R / 4)) { X <- scale(simulate_svar(mo, pl$n), scale = FALSE); W <- window_matrix(X, p); st <- cig_stats(X, p)
      sym <- function(E) E | t(E)
      screens <- list(t5 = sym(cig_select(st, k, p, "GMTS-ua", 0.05)), BIC = sym(cig_select(st, k, p, "BIC", 0.05)), SIN = sym(cig_select(st, k, p, "SIN", 0.05)),
                      ANW = sym(cig_estimate(X, p, "ANW")), oracle = Ct)
      R0 <- equiv(exact_bic(W, k), tp, k, m)
      for (sn in names(screens)) { E <- screens[[sn]]
        rows <- rbind(rows, data.frame(model = mo$name, n = pl$n, rep = (pl$chunk - 1) * R / 4 + r, screen = sn, R = R0, RE = equiv(exact_bic(W, k, E), tp, k, m), LE = loses(E, tp))) } }
    rows }
  do.call(rbind, mclapply(seq_len(nrow(plan)), one, mc.cores = cores, mc.preschedule = FALSE))
}

if (!length(a) || a[1] != "check") {
  mC <- model_C(); cat("model C spectral radius", companion_cov(mC)$rho, " population CIG, X_t -- Y_{t-1}:", true_cig(mC)[1, 4], "\n")
  res <- rbind(run_model(svar_example(), c(100, 200, 500, 2000), 500, 530000), run_model(mC, c(500, 2000, 10000), 500, 540000))
  write.csv(res, file.path(out, "paired.csv"), row.names = FALSE)
  agg <- aggregate(cbind(R, RE, LE, loss = R & !RE, gain = RE & !R, RLE = R & LE) ~ model + n + screen, res, mean)
  print(agg[order(agg$model, agg$n, agg$screen), ], digits = 3)
}
