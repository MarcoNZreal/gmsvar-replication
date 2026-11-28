# macro_fixedlag_perarrow.R -- per-arrow version of the decomposition in test_lag_caveat2.R (same resamples, seeds 970000 + b):
# for each of the six fitted arrows and each resample, its status (kept / reversed / neither) when everything is re-estimated (A)
# and when the contemporaneous links are re-estimated with the fit's lagged links held fixed (B).
suppressPackageStartupMessages({library(gmsvar); library(parallel)}); 
X <- as.matrix(read.csv("../archive/data/macro_us.csv")); k <- ncol(X); p <- 3; m <- k * (p + 1)
f0 <- gmsvar(X, p = p); tp <- f0$parents; idx <- which(gmsvar:::cpdag_cc(tp, k, m), arr.ind = TRUE)
sp <- function(pa) list(cc = lapply(pa, function(P) P[P <= k]), lag = lapply(pa, function(P) P[P > k])); mk <- function(cc, lg) lapply(seq_len(k), function(i) c(cc[[i]], lg[[i]]))
tS <- sp(tp); comp <- function(pa) gmsvar:::cpdag_cc(pa, k, m)
G0 <- window_matrix(scale(X, scale = FALSE), p); N <- nrow(G0)
mbb <- function(seed, block = 8) { set.seed(seed); nb <- ceiling(N / block); st <- sample.int(N - block + 1, nb, replace = TRUE); G0[unlist(lapply(st, function(s) s:(s + block - 1)))[seq_len(N)], ] }
adj <- function(pa) { A <- matrix(FALSE, k, k); for (i in 1:k) { q <- pa[[i]][pa[[i]] <= k]; A[i, q] <- A[q, i] <- TRUE }; A }
st <- function(Cm, pa) { A <- adj(pa); apply(idx, 1, function(z) if (!A[z[1], z[2]]) "absent" else if (Cm[z[1], z[2]]) "kept" else if (Cm[z[2], z[1]]) "reversed" else "unoriented") }
one <- function(b) { f <- gmsvar:::learn_dag(NULL, p, k, NULL, ebic_gamma = f0$ebic_gamma, G = mbb(970000 + b)); e <- sp(f$parents)
  data.frame(b = b, arrow = paste(colnames(X)[idx[, 1]], "->", colnames(X)[idx[, 2]]), A = st(comp(f$parents), f$parents), B = st(comp(mk(e$cc, tS$lag)), mk(e$cc, tS$lag))) }
res <- do.call(rbind, mclapply(1:2000, one, mc.cores = 2)); write.csv(res, "results/macro_fixedlag_perarrow4.csv", row.names = FALSE)
for (a in unique(res$arrow)) { x <- res[res$arrow == a, ]; cat(sprintf("%-18s kept %.3f reversed %.3f unoriented %.3f absent %.3f | same 4-way status in %.1f%%\n", a, mean(x$A == "kept"), mean(x$A == "reversed"), mean(x$A == "unoriented"), mean(x$A == "absent"), 100 * mean(x$A == x$B))) }
