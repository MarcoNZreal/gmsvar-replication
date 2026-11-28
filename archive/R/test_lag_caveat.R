# test_lag_caveat.R -- do errors in the estimated lag exclusions explain wrong or lost orientations?
# Simulation from the fitted macro SVAR (truth known), n = 202, true lag order. For each series we compute the compelled arrows of
#  (A) the estimated graph, (B) estimated contemporaneous links with the TRUE lagged parents, (C) TRUE contemporaneous links with the ESTIMATED lagged parents,
# and score the 7 true compelled arrows: right (compelled in the true direction), wrong (compelled reversed), free (not compelled / absent).
suppressPackageStartupMessages({library(gmsvar); library(parallel)})
args <- commandArgs(TRUE); R <- if (length(args)) as.integer(args[1]) else 200L; n <- if (length(args) > 1) as.integer(args[2]) else 202L
X <- as.matrix(read.csv("data/macro_us.csv")); k <- ncol(X); p <- 3; m <- k * (p + 1)
f0 <- gmsvar(X, p = p); mod <- f0$svar; tp <- f0$parents; C0 <- f0$compelled
split_pa <- function(pa) list(cc = lapply(pa, function(P) P[P <= k]), lag = lapply(pa, function(P) P[P > k]))
tpS <- split_pa(tp); idx <- which(C0, arr.ind = TRUE)
score <- function(pa) { Cm <- gmsvar:::cpdag_cc(pa, k, m); c(right = sum(Cm[idx]), wrong = sum(Cm[idx[, 2:1, drop = FALSE]]), free = nrow(idx) - sum(Cm[idx]) - sum(Cm[idx[, 2:1, drop = FALSE]])) }
one <- function(r) { set.seed(950000 + r); Y <- simulate_svar(mod, n); f <- gmsvar(Y, p = p); es <- split_pa(f$parents)
  mk <- function(cc, lg) lapply(seq_len(k), function(i) c(cc[[i]], lg[[i]], if (i > k) integer(0)))
  sA <- score(f$parents); sB <- score(mk(es$cc, tpS$lag)); sC <- score(mk(tpS$cc, es$lag))
  lag_err <- sum(sapply(seq_len(k), function(i) length(setdiff(es$lag[[i]], tpS$lag[[i]])) + length(setdiff(tpS$lag[[i]], es$lag[[i]]))))
  cc_err <- sum(sapply(seq_len(k), function(i) length(setdiff(es$cc[[i]], tpS$cc[[i]])) + length(setdiff(tpS$cc[[i]], es$cc[[i]]))))
  data.frame(rep = r, lag_err = lag_err, cc_err = cc_err, A_right = sA[["right"]], A_wrong = sA[["wrong"]], A_free = sA[["free"]],
             B_right = sB[["right"]], B_wrong = sB[["wrong"]], B_free = sB[["free"]], C_right = sC[["right"]], C_wrong = sC[["wrong"]], C_free = sC[["free"]]) }
res <- do.call(rbind, mclapply(seq_len(R), one, mc.cores = 2)); write.csv(res, sprintf("results/lag_caveat_n%d.csv", n), row.names = FALSE)
cat(sprintf("n = %d, %d series; truth: %d compelled contemporaneous arrows, %d lagged links\n", n, R, nrow(idx), sum(sapply(tpS$lag, length))))
cat(sprintf("mean over series (of the %d true arrows):\n", nrow(idx))); print(round(colMeans(res[, -1]), 2))
cat("\nA: all estimated.  B: estimated contemporaneous + true lags.  C: true contemporaneous + estimated lags.\n")
cat("correlation of lag errors with number of arrows right under A:", round(cor(res$lag_err, res$A_right), 2), "\n")
q <- res$lag_err <= median(res$lag_err); cat(sprintf("series with lag errors <= median (%g): right %.2f wrong %.2f free %.2f | above: right %.2f wrong %.2f free %.2f\n", median(res$lag_err), mean(res$A_right[q]), mean(res$A_wrong[q]), mean(res$A_free[q]), mean(res$A_right[!q]), mean(res$A_wrong[!q]), mean(res$A_free[!q])))
cat("series with no lag error:", sum(res$lag_err == 0), "; their mean right/wrong/free under A:", round(colMeans(res[res$lag_err == 0, c("A_right", "A_wrong", "A_free")]), 2), "\n")
