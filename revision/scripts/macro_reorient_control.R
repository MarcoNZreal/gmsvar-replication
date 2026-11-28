# macro_reorient_control.R -- control for macro_fixedlag_reorient.R: on each resample's contemporaneous skeleton (from the full refit),
# run the same exhaustive orientation search twice: (own) with the lagged edges the full refit selected in that resample, and
# (fit) with the original fit's lagged edges. Data, skeleton and optimiser are the same; only the lagged edges differ.
# Ties: all minimisers within 1e-8 of the minimum are kept; a link's status is recorded only if it is the same for all of them.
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
  f <- gmsvar:::learn_dag(NULL, p, k, NULL, ebic_gamma = g, G = G); A <- adj(f$parents); E <- which(A & upper.tri(A), arr.ind = TRUE)
  lagown <- lapply(f$parents, function(P) P[P > k])
  search <- function(lags) { sc <- c(); cls <- list()
    for (code in 0:(2^nrow(E) - 1)) { cc <- vector("list", k); for (e in seq_len(nrow(E))) { a <- E[e, 1]; c2 <- E[e, 2]; if (bitwAnd(code, 2^(e - 1))) cc[[c2]] <- c(cc[[c2]], a) else cc[[a]] <- c(cc[[a]], c2) }
      pa <- lapply(1:k, function(i) c(cc[[i]], lags[[i]])); if (!acyclic(pa)) next; sc <- c(sc, score(pa)); cls[[length(sc)]] <- st(comp(pa), pa) }
    best <- which(sc < min(sc) + 1e-8); S1 <- do.call(rbind, cls[best]); apply(S1, 2, function(z) if (length(unique(z)) == 1) z[1] else "tie") }
  data.frame(b = b, arrow = paste(colnames(X)[idx[, 1]], "->", colnames(X)[idx[, 2]]), full = st(comp(f$parents), f$parents), own = search(lagown), fit = search(lagfit)) }
res <- do.call(rbind, mclapply(1:2000, one, mc.cores = 2)); write.csv(res, "results/macro_reorient_control.csv", row.names = FALSE)
for (a in unique(res$arrow)) { x <- res[res$arrow == a, ]; cat(sprintf("%-18s kept: full %.3f own %.3f fit %.3f | ties own %d fit %d | own=full %.1f%% own=fit %.1f%%\n", a, mean(x$full == "kept"), mean(x$own == "kept"), mean(x$fit == "kept"), sum(x$own == "tie"), sum(x$fit == "tie"), 100 * mean(x$own == x$full), 100 * mean(x$own == x$fit))) }
cat("all six: own=full", mean(tapply(res$own == res$full, res$b, all)), " own=fit", mean(tapply(res$own == res$fit, res$b, all)), "\n")
