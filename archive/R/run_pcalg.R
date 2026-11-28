# pcalg GES and PC on the window data; skeleton errors on scored cells (same series/truth as run_ges.py)
suppressMessages(library(pcalg))
cfg <- list(M1=list(3,2,c(500,2000),20), R7=list(7,3,c(500,2000),20), K15=list(15,2,c(1000),5))
args <- commandArgs(TRUE); which <- if (length(args)) args else names(cfg); rows <- list()
for (mn in which) {
  k <- cfg[[mn]][[1]]; p <- cfg[[mn]][[2]]; ns <- cfg[[mn]][[3]]; reps <- cfg[[mn]][[4]]; m <- k*(p+1)
  tf <- function(r) as.matrix(read.table(if (mn == "R7") sprintf("tig/truth_R7_%d.txt", r) else sprintf("tig/truth_%s.txt", mn)))
  T <- tf(1)
  cells <- which(upper.tri(T), arr.ind=TRUE); cells <- cells[cells[,1] <= k | cells[,2] <= k, , drop=FALSE]
    for (n in ns) {
    eg <- ep <- tg <- tp <- numeric(0)
    for (r in 1:reps) { truth <- tf(r)[cells] != 0
      X <- matrix(scan(sprintf("tig/%s_n%d_r%d.txt", mn, n, r), quiet=TRUE), n, k, byrow=TRUE)
      G <- do.call(cbind, lapply(0:p, function(l) X[(p-l+1):(n-l), , drop=FALSE]))
      t0 <- proc.time()[3]
      sc <- new("GaussL0penObsScore", G, lambda = log(nrow(G))/2)
      g <- ges(sc); A <- as(g$essgraph, "matrix"); A <- (A != 0) | (t(A) != 0)
      tg <- c(tg, proc.time()[3]-t0); eg <- c(eg, sum(A[cells] != (truth != 0)))
      t0 <- proc.time()[3]
      pc.fit <- pc(list(C=cor(G), n=nrow(G)), indepTest=gaussCItest, alpha=1/sqrt(n), p=m)
      B <- as(pc.fit@graph, "matrix"); B <- (B != 0) | (t(B) != 0)
      tp <- c(tp, proc.time()[3]-t0); ep <- c(ep, sum(B[cells] != (truth != 0)))
    }
    cat(sprintf("%s n=%d reps=%d GES=%.2f (%.1fs) PC=%.2f (%.1fs)\n", mn, n, reps, mean(eg), mean(tg), mean(ep), mean(tp)), flush=TRUE)
  }
}
