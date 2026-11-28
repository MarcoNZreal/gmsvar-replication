# k15_matched.R -- Table 2, k = 15, n = 1000: our search on the ten exported series and on the first five (those used by pcalg, tpc, bnlearn)
suppressPackageStartupMessages(library(gmsvar)); source("R/gm.R"); source("R/dag.R"); source("R/pc_ts.R")
m <- get_model("K15"); k <- nrow(m$A0); p <- length(m$A); tp <- true_parents(m); mm <- k * (p + 1)
T <- matrix(0L, mm, mm); for (i in 1:k) for (j in tp[[i]]) { T[i, j] <- 1L; T[j, i] <- 1L }
cells <- which(upper.tri(T), arr.ind = TRUE); cells <- cells[cells[, 1] <= k | cells[, 2] <= k, , drop = FALSE]
set.seed(900 + 1000 + k); res <- NULL
for (r in 1:10) { X <- simulate_svar(m, 1000)
  e <- sapply(c(0, 0.5), function(g) { f <- gmsvar::gmsvar(X, p = p, ebic_gamma = g); A <- matrix(FALSE, mm, mm); for (i in 1:k) for (j in f$parents[[i]]) A[i, j] <- A[j, i] <- TRUE; sum(A[cells] != (T[cells] != 0)) })
  res <- rbind(res, data.frame(rep = r, bic = e[1], ebic = e[2])); print(tail(res, 1)) }
write.csv(res, "results/k15_matched.csv", row.names = FALSE)
cat("ten series: BIC", mean(res$bic), "EBIC", mean(res$ebic), "\nfirst five: BIC", mean(res$bic[1:5]), "EBIC", mean(res$ebic[1:5]), "\n")
