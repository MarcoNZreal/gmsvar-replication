# test_lag_caveat2.R -- (1) controls for test_lag_caveat.R; (2) the same decomposition on the moving-block bootstrap of the real macro data.
suppressPackageStartupMessages({library(gmsvar); library(parallel)})
X <- as.matrix(read.csv("data/macro_us.csv")); k <- ncol(X); p <- 3; m <- k * (p + 1); n <- nrow(X)
f0 <- gmsvar(X, p = p); mod <- f0$svar; tp <- f0$parents; C0 <- f0$compelled; idx <- which(C0, arr.ind = TRUE)
sp <- function(pa) list(cc = lapply(pa, function(P) P[P <= k]), lag = lapply(pa, function(P) P[P > k]))
mk <- function(cc, lg) lapply(seq_len(k), function(i) c(cc[[i]], lg[[i]]))
tS <- sp(tp); comp <- function(pa) gmsvar:::cpdag_cc(pa, k, m)
sc <- function(Cm) c(right = sum(Cm[idx]), wrong = sum(Cm[idx[, 2:1, drop = FALSE]]))
nolag <- lapply(seq_len(k), function(i) integer(0)); ar_only <- lapply(seq_len(k), function(i) i + k)   # window index of X_i(t-1) is k + i
cat("controls (true contemporaneous links): true lags", sc(comp(mk(tS$cc, tS$lag))), "| AR terms only", sc(comp(mk(tS$cc, ar_only))), "| no lagged parents", sc(comp(mk(tS$cc, nolag))), "\n")
# window bootstrap, as gmsvar_boot() of version 0.5.0: blocks of rows of the window matrix, so that no lag history crosses a join between blocks
G0 <- window_matrix(scale(X, scale = FALSE), p); N <- nrow(G0)
mbb <- function(seed, block = 8) { set.seed(seed); nb <- ceiling(N / block); st <- sample.int(N - block + 1, nb, replace = TRUE); G0[unlist(lapply(st, function(s) s:(s + block - 1)))[seq_len(N)], ] }
one <- function(b) { f <- gmsvar:::learn_dag(NULL, p, k, NULL, ebic_gamma = f0$ebic_gamma, G = mbb(970000 + b)); f$compelled <- comp(f$parents); e <- sp(f$parents)
  A <- sc(f$compelled); B <- sc(comp(mk(e$cc, tS$lag))); C <- sc(comp(mk(tS$cc, e$lag)))
  same_cc <- identical(lapply(e$cc, sort), lapply(tS$cc, sort)); same_lag <- identical(lapply(e$lag, sort), lapply(tS$lag, sort))
  lag_diff <- sum(sapply(seq_len(k), function(i) length(setdiff(e$lag[[i]], tS$lag[[i]])) + length(setdiff(tS$lag[[i]], e$lag[[i]]))))
  data.frame(b = b, A_right = A[["right"]], A_wrong = A[["wrong"]], B_right = B[["right"]], B_wrong = B[["wrong"]], C_right = C[["right"]], C_wrong = C[["wrong"]],
             same_cc = same_cc, same_lag = same_lag, lag_diff = lag_diff) }
res <- do.call(rbind, mclapply(1:2000, one, mc.cores = 2)); write.csv(res, "results/lag_caveat_boot.csv", row.names = FALSE)
cat(sprintf("\nBootstrap of the real data (2000 moving-block resamples of window rows), the %d arrows of the fit:\n", sum(sapply(f0$parents, function(P) sum(P <= k)))))
cat("mean number identified in the same direction as the fit / reversed:  A (all re-estimated) ", round(c(mean(res$A_right), mean(res$A_wrong)), 2), "\n")
cat("                                                                  B (re-estimated contemporaneous links, fit's lags) ", round(c(mean(res$B_right), mean(res$B_wrong)), 2), "\n")
cat("                                                                  C (fit's contemporaneous links, re-estimated lags) ", round(c(mean(res$C_right), mean(res$C_wrong)), 2), "\n")
cat("resamples with contemporaneous skeleton and directions identical to the fit:", mean(res$same_cc), "; lag structure identical:", mean(res$same_lag), "; mean lag-parent differences:", round(mean(res$lag_diff), 1), "\n")
