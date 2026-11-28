# macro_fixedlag_reorient.R -- stronger version of the fixed-lag check: in each bootstrap resample keep only the SKELETON of the
# contemporaneous links selected by the full refit, fix the lagged parents at those of the original fit, choose the directions of the
# contemporaneous links by minimising the extended-BIC score over all acyclic orientations of that skeleton, and recompute the class.
# Same 2,000 window-row resamples and seeds as test_lag_caveat2.R / macro_fixedlag_perarrow4.R.
suppressPackageStartupMessages({library(gmsvar); library(parallel)}); 
X <- as.matrix(read.csv("../archive/data/macro_us.csv")); k <- ncol(X); p <- 3; m <- k * (p + 1)
f0 <- gmsvar(X, p = p); tp <- f0$parents; g <- f0$ebic_gamma; idx <- which(gmsvar:::cpdag_cc(tp, k, m), arr.ind = TRUE)
lagfit <- lapply(tp, function(P) P[P > k]); comp <- function(pa) gmsvar:::cpdag_cc(pa, k, m)
G0 <- window_matrix(scale(X, scale = FALSE), p); N <- nrow(G0)
mbb <- function(seed, block = 8) { set.seed(seed); nb <- ceiling(N / block); st <- sample.int(N - block + 1, nb, replace = TRUE); G0[unlist(lapply(st, function(s) s:(s + block - 1)))[seq_len(N)], ] }
adj <- function(pa) { A <- matrix(FALSE, k, k); for (i in 1:k) { q <- pa[[i]][pa[[i]] <= k]; A[i, q] <- A[q, i] <- TRUE }; A }
st <- function(Cm, pa) { A <- adj(pa); apply(idx, 1, function(z) if (!A[z[1], z[2]]) "absent" else if (Cm[z[1], z[2]]) "kept" else if (Cm[z[2], z[1]]) "reversed" else "unoriented") }
acyclic <- function(pa) { cc <- lapply(pa, function(P) P[P <= k]); left <- 1:k; repeat { src <- left[sapply(left, function(i) all(!(cc[[i]] %in% left)))]; if (!length(src)) return(length(left) == 0); left <- setdiff(left, src); if (!length(left)) return(TRUE) } }
one <- function(b) { G <- mbb(970000 + b); S <- cov(G) * (N - 1) / N; pen <- log(N) + 2 * g * log(m - 1)
  score <- function(pa) sum(sapply(1:k, function(i) { P <- pa[[i]]; r <- if (length(P)) S[i, i] - sum(S[P, i] * solve(S[P, P, drop = FALSE], S[P, i])) else S[i, i]; N * log(r) + length(P) * pen }))
  f <- gmsvar:::learn_dag(NULL, p, k, NULL, ebic_gamma = g, G = G); A <- adj(f$parents); E <- which(A & upper.tri(A), arr.ind = TRUE); best <- NULL; bs <- Inf
  for (code in 0:(2^nrow(E) - 1)) { cc <- vector("list", k); for (e in seq_len(nrow(E))) { a <- E[e, 1]; c2 <- E[e, 2]; if (bitwAnd(code, 2^(e - 1))) cc[[c2]] <- c(cc[[c2]], a) else cc[[a]] <- c(cc[[a]], c2) }
    pa <- lapply(1:k, function(i) c(cc[[i]], lagfit[[i]])); if (!acyclic(pa)) next; s <- score(pa); if (s < bs - 1e-9) { bs <- s; best <- pa } }
  data.frame(b = b, arrow = paste(colnames(X)[idx[, 1]], "->", colnames(X)[idx[, 2]]), full = st(comp(f$parents), f$parents), reoriented = st(comp(best), best)) }
res <- do.call(rbind, mclapply(1:2000, one, mc.cores = 2)); write.csv(res, "results/macro_fixedlag_reorient.csv", row.names = FALSE)
for (a in unique(res$arrow)) { x <- res[res$arrow == a, ]; cat(sprintf("%-18s full kept %.3f rev %.3f | reoriented kept %.3f rev %.3f unor %.3f | same status %.1f%%\n", a, mean(x$full == "kept"), mean(x$full == "reversed"), mean(x$reoriented == "kept"), mean(x$reoriented == "reversed"), mean(x$reoriented == "unoriented"), 100 * mean(x$full == x$reoriented))) }
cat("all six agree in", mean(tapply(res$full == res$reoriented, res$b, all)), "of resamples\n")
