# Compare our SIN (Sidak-Holm step-down on Fisher-z p-values) with the SIN package (0.6, from the CRAN archive mirror), same window data.
suppressMessages(library(SIN))
source("R/gm.R"); source("R/dag.R")
for (cf in list(c("M1", 500, 100), c("R7", 2000, 50), c("K15", 1000, 20))) {
  m <- get_model(cf[1]); k <- nrow(m$A0); p <- length(m$A); n <- as.integer(cf[2]); mm <- k * (p + 1); dis <- 0; tot <- 0; dmax <- 0; ours_n <- 0; pk_n <- 0
  set.seed(5); for (r in seq_len(as.integer(cf[3]))) {
    X <- simulate_svar(m, n); S <- cigts_stats(X, p); G <- window_mat(X, p); N <- nrow(G)
    ours <- select_edges(S, k, p, "SIN", alpha = 0.05); ours <- ours | t(ours)
    pv <- sinUG(cov(G), N); pk <- pv < 0.05; diag(pk) <- FALSE; off <- row(ours) != col(ours)
    dis <- dis + sum((ours != pk)[off]) / 2; tot <- tot + mm * (mm - 1) / 2; ours_n <- ours_n + sum(ours[off]) / 2; pk_n <- pk_n + sum(pk[off]) / 2 }
  cat(sprintf("%s n=%d: pairs %d, edges selected ours %d, package %d, disagreements %d\n", cf[1], n, tot, ours_n, pk_n, dis))
}
