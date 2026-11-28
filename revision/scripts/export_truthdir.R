# directed contemporaneous truth for the exported series: D[i, j] = 1 if X_j,t -> X_i,t
source("R/gm.R"); source("R/dag.R")
wr <- function(m, f) { k <- nrow(m$A0); D <- (m$A0 != 0) * 1L; diag(D) <- 0L; write.table(D, f, row.names = FALSE, col.names = FALSE) }
wr(get_model("M1"), "../archive/tig/truthdir_M1.txt"); wr(get_model("K15"), "../archive/tig/truthdir_K15.txt"); for (r in 1:20) wr(r7_model(r), sprintf("../archive/tig/truthdir_R7_%d.txt", r))
