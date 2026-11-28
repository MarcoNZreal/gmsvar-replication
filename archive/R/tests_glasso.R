source("R/gm.R"); source("R/glasso.R")
set.seed(1); m <- get_model("M1"); X <- simulate_svar(m, 500); G <- window_mat(X, 2); S <- cor(G); N <- nrow(G)
ok <- TRUE
for (lam in c(0.3, 0.1, 0.03, 0.005)) {
  f <- glasso_fit(S, lam, maxit = 500, tol = 1e-8); D <- f$W - S; p <- nrow(S); off <- row(S) != col(S)
  kkt_zero <- all(abs(D[off & !f$edges]) <= lam + 1e-5)
  kkt_nz <- all(abs(abs(D[off & f$edges]) - lam) < 1e-4)
  inv <- max(abs(f$W %*% f$Theta - diag(p))) < 1e-4
  cat(sprintf("lambda=%.3f  edges=%d iters=%d  KKT(zeros)=%s KKT(nonzeros)=%s W Theta=I:%s\n", lam, sum(f$edges)/2, f$iter, kkt_zero, kkt_nz, inv))
  ok <- ok && kkt_zero && kkt_nz && inv
}
f0 <- glasso_fit(S, 1e-6, maxit = 500, tol = 1e-9); cat("lambda->0 vs inverse sample corr:", max(abs(f0$Theta - solve(S))), "\n")
cat(if (ok) "[PASS] glasso satisfies KKT conditions\n" else "[FAIL] glasso\n")

## entry-wise penalty (lag-lag block unpenalised): KKT with Lam
k <- 3; mm <- 9; pen <- matrix(1, mm, mm); pen[(k+1):mm, (k+1):mm] <- 0
lam <- 0.05; P <- pen * lam; diag(P) <- lam
f <- glasso_fit(S, P, maxit = 500, tol = 1e-8); D <- f$W - S; off <- row(S) != col(S)
z <- off & (P > 0) & !f$edges; nzp <- off & (P > 0) & f$edges; free <- off & (P == 0)
ok2 <- all(abs(D[z]) <= P[z] + 1e-5) && all(abs(abs(D[nzp]) - P[nzp]) < 1e-4) && all(abs(D[free & f$edges]) < 1e-4)
cat(if (ok2) "[PASS] glasso with entry-wise penalties satisfies KKT conditions\n" else "[FAIL] glasso entry-wise\n")
