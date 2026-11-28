# tpc (tiered PC, Witte et al.) on window data, tiers = lag; skeleton errors on scored cells
suppressMessages({library(pcalg); library(tpc)})
cfg <- list(M1=list(3,2,c(500,2000),20), R7=list(7,3,c(500,2000),20), K15=list(15,2,c(1000),5))
args <- commandArgs(TRUE); mm <- as.numeric(args[1]); which <- args[-1]
for (mn in which) {
  k <- cfg[[mn]][[1]]; p <- cfg[[mn]][[2]]; ns <- cfg[[mn]][[3]]; reps <- cfg[[mn]][[4]]; m <- k*(p+1)
  tf <- function(r) as.matrix(read.table(if (mn == "R7") sprintf("tig/truth_R7_%d.txt", r) else sprintf("tig/truth_%s.txt", mn)))
  T <- tf(1)
  cells <- which(upper.tri(T), arr.ind=TRUE); cells <- cells[cells[,1] <= k | cells[,2] <= k, , drop=FALSE]
  tiers <- rep(p+1 - rep(0:p, each=k), 1)   # lag p -> tier 1, current -> tier p+1
  for (n in ns) for (a in c(0.01, 0.05)) {
    e <- tm <- numeric(0)
    for (r in 1:reps) { truth <- tf(r)[cells] != 0
      X <- matrix(scan(sprintf("tig/%s_n%d_r%d.txt", mn, n, r), quiet=TRUE), n, k, byrow=TRUE)
      G <- do.call(cbind, lapply(0:p, function(l) X[(p-l+1):(n-l), , drop=FALSE])); t0 <- proc.time()[3]
      fit <- tpc(list(C=cor(G), n=nrow(G)), indepTest=gaussCItest, alpha=a, labels=as.character(1:m), tiers=tiers, m.max=mm)
      A <- as(fit@graph, "matrix"); A <- (A != 0) | (t(A) != 0)
      tm <- c(tm, proc.time()[3]-t0); e <- c(e, sum(A[cells] != truth)) }
    cat(sprintf("%s n=%d alpha=%.2f m.max=%g reps=%d tpc=%.2f (%.1fs)\n", mn, n, a, mm, reps, mean(e), mean(tm)), flush=TRUE) } }
