# series and truth files for the external-package checks on the random designs R7 (replication r uses design r, r = 1..20)
source("R/gm.R"); source("R/dag.R")
k <- 7; p <- 3; mm <- k * (p + 1)
for (r in 1:R7_NDES) { m <- r7_model(r); tp <- true_parents(m)
  T <- matrix(0L, mm, mm); for (i in 1:k) for (j in tp[[i]]) { T[i, j] <- 1L; T[j, i] <- 1L }
  write.table(T, sprintf("tig/truth_R7_%d.txt", r), row.names = FALSE, col.names = FALSE) }
for (n in c(500, 2000)) { set.seed(7700 + n); for (r in 1:R7_NDES) { X <- simulate_svar(r7_model(r), n); write.table(X, sprintf("tig/R7_n%d_r%d.txt", n, r), row.names = FALSE, col.names = FALSE) } }
