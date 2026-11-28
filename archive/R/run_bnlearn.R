# bnlearn hill climbing (BIC-g) with a time-ordering blacklist on window data; skeleton errors on scored cells
suppressMessages(library(bnlearn))
cfg <- list(M1=list(3,2,c(500,2000),20), R7=list(7,3,c(500,2000),20), K15=list(15,2,c(1000),5))
which <- commandArgs(TRUE)
for (mn in which) {
  k <- cfg[[mn]][[1]]; p <- cfg[[mn]][[2]]; ns <- cfg[[mn]][[3]]; reps <- cfg[[mn]][[4]]; m <- k*(p+1)
  tf <- function(r) as.matrix(read.table(if (mn == "R7") sprintf("tig/truth_R7_%d.txt", r) else sprintf("tig/truth_%s.txt", mn)))
  T <- tf(1)
  cells <- which(upper.tri(T), arr.ind=TRUE); cells <- cells[cells[,1] <= k | cells[,2] <= k, , drop=FALSE]
  lag <- rep(0:p, each=k); nm <- paste0("V", 1:m)
  bl <- do.call(rbind, lapply(1:m, function(i) { j <- which(lag < lag[i]); if (length(j)) cbind(from=nm[j], to=nm[i]) }))  # no arcs from newer to older
  bl <- bl[ lag[match(bl[,"from"], nm)] < lag[match(bl[,"to"], nm)], , drop=FALSE]
  for (n in ns) for (alg in c("hc", "tabu")) {
    e <- tm <- numeric(0)
    for (r in 1:reps) { truth <- tf(r)[cells] != 0
      X <- matrix(scan(sprintf("tig/%s_n%d_r%d.txt", mn, n, r), quiet=TRUE), n, k, byrow=TRUE)
      G <- as.data.frame(do.call(cbind, lapply(0:p, function(l) X[(p-l+1):(n-l), , drop=FALSE]))); names(G) <- nm; t0 <- proc.time()[3]
      fit <- if (alg == "hc") hc(G, score="bic-g", blacklist=bl) else tabu(G, score="bic-g", blacklist=bl)
      A <- matrix(FALSE, m, m, dimnames=list(nm, nm)); a <- arcs(fit); if (nrow(a)) A[cbind(a[,1], a[,2])] <- TRUE; A <- A | t(A)
      tm <- c(tm, proc.time()[3]-t0); e <- c(e, sum(A[cells] != truth)) }
    cat(sprintf("%s n=%d %s reps=%d skel_err=%.2f (%.1fs)\n", mn, n, alg, reps, mean(e), mean(tm)), flush=TRUE) } }
