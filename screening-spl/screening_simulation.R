# Run from the directory containing this script with Rscript screening_simulation.R
# Only standard R packages are used. Output is written to results/.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(17591)
M <- 1000L
batch <- 100L
stopifnot(M %% batch == 0L)
dir.create("results", showWarnings = FALSE)

# Window order X,Y,X1,Y1,X2,Y2. In a mask the low bit selects the
# other current variable. The other four bits select X1,Y1,X2,Y2.
mask <- 0:31
bits <- outer(mask, 2^(0:4), function(m, b) (m %/% b) %% 2 == 1)
parents <- lapply(1:2, function(i)
  lapply(mask+1L, function(j) c(3L-i,3:6)[bits[j,]]))
graphs <- expand.grid(x = mask, y = mask)
graphs <- subset(graphs, x %% 2 == 0 | y %% 2 == 0)
truth <- which(graphs$x == 14 & graphs$y == 5)
stopifnot(nrow(graphs) == 768, length(truth) == 1)
ix <- graphs$x + 1L
iy <- graphs$y + 1L

# Centring accounts for intercepts. C uses divisor N.
local_scores <- function(C, i, N) {
  v <- vapply(parents[[i]], function(P) {
    if (!length(P)) return(C[i,i])
    w <- C[P,i]
    C[i,i] - sum(w * solve(C[P,P,drop=FALSE], w))
  }, numeric(1))
  N * log(v) + lengths(parents[[i]]) * log(N)
}

analyse <- function(Z, N, cuts) {
  C <- crossprod(scale(Z, center=TRUE, scale=FALSE))/N
  precision <- solve(C)
  rho <- -cov2cor(precision)
  diag(rho) <- 0
  Tstat <- sqrt(N-6) * abs(rho)/sqrt(1-rho^2)
  score <- local_scores(C,1,N)[ix] + local_scores(C,2,N)[iy]
  best <- function(ok) as.integer(ok[truth] && score[truth] < min(score[ok & seq_along(score)!=truth]))
  # Return the number of feasible structures as a measure of search space.
  screen <- function(cut) {
    ax <- sum(2^(0:4) * (Tstat[1,c(2,3:6)] > cut))
    ay <- sum(2^(0:4) * (Tstat[2,c(1,3:6)] > cut))
    ok <- bitwAnd(graphs$x, ax) == graphs$x & bitwAnd(graphs$y, ay) == graphs$y
    c(focal=as.integer(Tstat[1,4] > cut), all=as.integer(ok[truth]),
      recovery=best(ok), candidates=sum(ok))
  }
  c(none=best(rep(TRUE,768)), fixed=screen(cuts[1]), bic=screen(cuts[2]))
}

simulate_cell <- function(N, a, gap) {
  b <- a + gap
  cuts <- c(qt(.975,N-6), sqrt(log(N)))
  idx <- 201:(N+200)
  pieces <- vector("list",M %/% batch)
  for (j in seq_along(pieces)) {
    # Each column is an independent series. Rows 1 and 2 are initial values.
    X <- matrix(rnorm((N+200)*batch), N+200, batch)
    Y <- matrix(rnorm((N+200)*batch), N+200, batch)
    for (s in 3:(N+200)) {
      X[s,] <- X[s,] + a*(X[s-1,]+X[s-2,]+Y[s-1,])
      Y[s,] <- Y[s,] + X[s,] + b*Y[s-1,]
    }
    pieces[[j]] <- t(vapply(seq_len(batch), function(i) {
      Z <- cbind(X[idx,i],Y[idx,i],X[idx-1,i],Y[idx-1,i],X[idx-2,i],Y[idx-2,i])
      analyse(Z,N,cuts)
    },numeric(9)))
  }
  data.frame(N=N,a=a,gap=gap,replicate=seq_len(M),do.call(rbind,pieces))
}
cells <- list()
for (N in c(2000L,10000L)) for (a in c(.10,.15)) for (gap in c(0,.03,.06,.09)) {
  message("N=", N, " a=", a, " gap=",gap)
  cells[[length(cells)+1L]] <- simulate_cell(N,a,gap)
}
runs <- do.call(rbind,cells)
for (rule in c("fixed","bic")) {
  all_kept <- runs[[paste0(rule,".all")]]
  recovered <- runs[[paste0(rule,".recovery")]]
  stopifnot(all_kept <= runs[[paste0(rule,".focal")]],
            recovered <= all_kept, runs$none * all_kept <= recovered)
}
means <- do.call(rbind, lapply(cells, function(d)
  data.frame(d[1,1:3],as.list(colMeans(d[,-(1:4)])))))
cols <- c("none","fixed.recovery","bic.recovery")
tab <- merge(means[means$N==2000,c("a","gap",cols)],
             means[means$N==10000,c("a","gap",cols)],
             by=c("a","gap"),suffixes=c(".2000",".10000"))
tab <- tab[order(tab$a,tab$gap),]
write.csv(runs, "results/replications.csv",row.names=FALSE)
write.csv(means, "results/summary.csv",row.names=FALSE)
write.csv(tab, "results/table2.csv",row.names=FALSE)
writeLines(capture.output(sessionInfo()),"results/sessionInfo.txt")
print(tab,row.names=FALSE)
