# macro_fitdag_reslags.R -- Paper 2 check: keep the fit's contemporaneous DAG, give it each resample's lagged links, recompute the class.
suppressPackageStartupMessages({library(gmsvar); library(parallel)})
X <- as.matrix(read.csv("../archive/data/macro_us.csv")); k <- ncol(X); p <- 3; m <- k * (p + 1)
f0 <- gmsvar(X, p = p); tp <- f0$parents; idx <- which(gmsvar:::cpdag_cc(tp, k, m), arr.ind = TRUE)
sp <- function(pa) list(cc = lapply(pa, function(P) P[P <= k]), lag = lapply(pa, function(P) P[P > k])); mk <- function(cc, lg) lapply(seq_len(k), function(i) c(cc[[i]], lg[[i]]))
tS <- sp(tp); G0 <- window_matrix(scale(X, scale = FALSE), p); N <- nrow(G0)
mbb <- function(seed, block = 8) { set.seed(seed); nb <- ceiling(N / block); st <- sample.int(N - block + 1, nb, replace = TRUE); G0[unlist(lapply(st, function(s) s:(s + block - 1)))[seq_len(N)], ] }
one <- function(b) { f <- gmsvar:::learn_dag(NULL, p, k, NULL, ebic_gamma = f0$ebic_gamma, G = mbb(970000 + b)); e <- sp(f$parents)
  C <- gmsvar:::cpdag_cc(mk(tS$cc, e$lag), k, m); all(C[idx]) }
r <- unlist(mclapply(1:2000, one, mc.cores = 2)); cat("fit's DAG with resample lags: all six compelled as fitted in", mean(r), "of resamples\n")
