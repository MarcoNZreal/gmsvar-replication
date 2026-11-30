# r7_partial_cor.R -- population window partial correlations (each pair given all other window variables) in the 20 R7 designs
suppressPackageStartupMessages(library(gmsvar)); k <- 7; p <- 3; m <- k * (p + 1); res <- NULL
for (s in 7001:7020) { d <- random_svar(k, p, parents = 1.5, off1 = 12, off2 = 9, seed = s); A0i <- solve(d$A0)
  Al <- if (is.list(d$A)) d$A else lapply(1:p, function(l) d$A[, ((l - 1) * k + 1):(l * k)])
  Phi <- c(lapply(Al, function(A) A0i %*% A), list(matrix(0, k, k))); F <- matrix(0, m, m); F[1:k, ] <- do.call(cbind, Phi); F[(k + 1):m, 1:(m - k)] <- diag(m - k)
  Q <- matrix(0, m, m); Q[1:k, 1:k] <- A0i %*% diag(d$sig2) %*% t(A0i)
  V <- matrix(solve(diag(m^2) - kronecker(F, F), c(Q)), m, m); P <- solve(V); pc <- -cov2cor(P)
  sel <- outer(1:m, 1:m, function(i, j) i < j & (i <= k | j <= k)); x <- abs(pc[sel]); nz <- x > 1e-8
  tp <- true_parent_sets(d); nedge <- sum(sapply(tp, length)); ew <- unlist(lapply(1:k, function(i) abs(pc[i, tp[[i]]])))
  res <- rbind(res, data.frame(seed = s, edges = nedge, nonzero = sum(nz), below10 = sum(nz & x < 0.10), edge_below10 = sum(ew < 0.10), rho = max(Mod(eigen(F[1:(k*p),1:(k*p)])$values)))) }
print(res); print(colMeans(res[, -1]))
