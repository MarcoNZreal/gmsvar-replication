suppressPackageStartupMessages(library(gmsvar))
M <- as.matrix(read.csv("../archive/data/macro_us.csv")); f <- gmsvar(M); k <- 6; p <- f$p; m <- k*(p+1)
cat("p =", p, " pmax default:", formals(gmsvar)$pmax, " N =", nrow(M) - p, "\n")
co <- f$svar; A0 <- co$A0; Al <- co$A; Phi <- lapply(Al, function(a) solve(A0, a))
C <- matrix(0, k*p, k*p); C[1:k, ] <- do.call(cbind, Phi); if (p > 1) C[(k+1):(k*p), 1:(k*(p-1))] <- diag(k*(p-1))
cat("companion spectral radius:", max(Mod(eigen(C)$values)), "\n")
G <- window_matrix(scale(M, scale = FALSE), p); Y <- G[, 1:k]; X <- G[, (k+1):m]
E <- sapply(1:k, function(i) { P <- f$parents[[i]]; if (length(P)) resid(lm(G[, i] ~ G[, P, drop = FALSE])) else G[, i] - mean(G[, i]) }); colnames(E) <- colnames(M)
ac1 <- function(x) { x <- x - mean(x); sum(x[-1] * x[-length(x)]) / sum(x^2) }
print(round(rbind(sq_ac1 = apply(E^2, 2, ac1), kurtosis = apply(E, 2, function(e) mean((e - mean(e))^4) / mean((e - mean(e))^2)^2)), 2))

