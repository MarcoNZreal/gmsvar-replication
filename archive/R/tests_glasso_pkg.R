# Compare our glasso with the CRAN package glasso (1.11) on simulated windows.  Rscript R/tests_glasso_pkg.R
source("R/gm.R"); source("R/glasso.R"); library(glasso)
for (cf in list(c("M1", 500), c("R7", 2000), c("K15", 1000))) {
  m <- get_model(cf[1]); k <- nrow(m$A0); p <- length(m$A); set.seed(11); X <- simulate_svar(m, as.integer(cf[2])); S <- cor(window_mat(X, p))
  lam0 <- max(abs(S[row(S) != col(S)]))
  for (f in c(0.5, 0.1, 0.02)) {
    lam <- f * lam0; a <- glasso_fit(S, lam, tol = 1e-8, maxit = 500); b <- glasso::glasso(S, rho = lam, thr = 1e-8, maxit = 1000)
    ea <- abs(a$Theta) > 1e-8; eb <- abs(b$wi) > 1e-8; off <- row(S) != col(S)
    cat(sprintf("%s lam=%.3f: max|Theta diff| = %.2e; edges ours %d, package %d, disagreements %d\n", cf[1], lam, max(abs(a$Theta - b$wi)),
                sum(ea[off])/2, sum(eb[off])/2, sum((ea != eb)[off])/2))
  }
}
