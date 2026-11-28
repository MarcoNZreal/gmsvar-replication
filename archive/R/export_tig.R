source("R/gm.R"); source("R/dag.R")
cfg <- list(list("M1",c(500,2000),20), list("M2",c(500,2000,10000),20), list("K15",c(1000,3000),10))
for (cf in cfg) { mn <- cf[[1]]; m <- get_model(mn); k <- nrow(m$A0); p <- length(m$A); tp <- true_parents(m); mm <- k*(p+1)
  T <- matrix(0L, mm, mm); for (i in 1:k) for (j in tp[[i]]) { T[i,j] <- 1L; T[j,i] <- 1L }
  write.table(T, sprintf("tig/truth_%s.txt", mn), row.names=FALSE, col.names=FALSE)
  for (n in cf[[2]]) { set.seed(900 + n + k); for (r in seq_len(cf[[3]])) { X <- simulate_svar(m, n); write.table(X, sprintf("tig/%s_n%d_r%d.txt", mn, n, r), row.names=FALSE, col.names=FALSE) } } }
