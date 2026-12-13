# screening_052.R -- simulations of the screening paper with gmsvar 0.5.2 (residual df N - m; same seeds as screening_051.R) (exported functions only).
# Part "edges": edge selection on the scored cells (pairs with at least one current variable) by the t-test at 5%, Benjamini-Hochberg,
#   the BIC cutoff and SIN (Sidak-Holm on Fisher z), all from cig_select(cig_stats()); AUC of the common ranking |t|.
# Part "search": full search with the BIC after each screen (none, t-test 5%, SIN, adaptive node-wise lasso, true CIG) and without a
#   screen with the extended BIC (gamma = 0.5).
# Usage (from revision/):  Rscript scripts/screening_052.R edges|search [cores]   -> results/screening052/*.csv
suppressPackageStartupMessages({library(gmsvar); library(parallel)}); stopifnot(packageVersion("gmsvar") >= "0.5.2")
a <- commandArgs(TRUE); part <- a[1]; cores <- if (length(a) > 1) as.integer(a[2]) else 2L
out <- "results/screening052"
design <- function(model, d) if (model == "M1") svar_example() else random_svar(7, 3, parents = 1.5, off1 = 12, off2 = 9, seed = 7000 + d)
ndes <- function(model) if (model == "M1") 1 else 20
# population CIG of the window from the companion form; returns logical m x m (TRUE = non-zero partial correlation)
true_cig <- function(mo) { k <- nrow(mo$A0); p <- length(mo$A); m <- k * (p + 1); A0i <- solve(mo$A0)
  Phi <- c(lapply(mo$A, function(A) A0i %*% A), list(matrix(0, k, k))); F <- matrix(0, m, m); F[1:k, ] <- do.call(cbind, Phi); F[(k + 1):m, 1:(m - k)] <- diag(m - k)
  Q <- matrix(0, m, m); Q[1:k, 1:k] <- A0i %*% diag(mo$sig2) %*% t(A0i); V <- matrix(solve(diag(m^2) - kronecker(F, F), c(Q)), m, m)
  pc <- -cov2cor(solve(V)); abs(pc) > 1e-8 }
scored <- function(k, m) { S <- outer(1:m, 1:m, function(i, j) i < j & (i <= k | j <= k)); S }
auc <- function(score, truth) { r <- rank(score); n1 <- sum(truth); n0 <- sum(!truth); (sum(r[truth]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
if (part == "edges") {
  plan <- rbind(data.frame(model = "M1", n = c(100, 500), R = 200), data.frame(model = "R7", n = c(100, 500, 2000, 5000), R = 1000), data.frame(model = "R7", n = 50000, R = 200))
  one <- function(i) { pl <- plan[i, ]; set.seed(510000 + 1000 * i); rows <- NULL
    for (r in seq_len(pl$R)) { d <- ((r - 1) %% ndes(pl$model)) + 1; mo <- design(pl$model, d); k <- nrow(mo$A0); p <- length(mo$A); m <- k * (p + 1)
      T <- true_cig(mo); S <- scored(k, m); X <- simulate_svar(mo, pl$n); st <- cig_stats(scale(X, scale = FALSE), p)
      tt <- T[S]; at <- abs(st$t[S])
      for (meth in c("GMTS-ua", "BH", "BIC", "SIN")) { E <- cig_select(st, k, p, meth, 0.05); e <- E[S]
        rows <- rbind(rows, data.frame(model = pl$model, n = pl$n, rep = r, method = meth, tpr = mean(e[tt]), fpr = mean(e[!tt]), anyfalse = any(e & !tt), auc = auc(at, tt))) } }
    rows }
  res <- do.call(rbind, mclapply(seq_len(nrow(plan)), one, mc.cores = cores, mc.preschedule = FALSE))
  write.csv(res, file.path(out, "edges.csv"), row.names = FALSE)
  print(aggregate(cbind(tpr, fpr, anyfalse, auc) ~ model + n + method, res, mean), digits = 3)
}
if (part == "search") {
  plan <- rbind(data.frame(model = "M1", n = c(100, 200, 500, 2000), R = 200), data.frame(model = "R7", n = c(200, 500, 2000, 10000), R = 100))
  one <- function(i) { pl <- plan[i, ]; set.seed(520000 + 1000 * i); rows <- NULL
    for (r in seq_len(pl$R)) { d <- ((r - 1) %% ndes(pl$model)) + 1; mo <- design(pl$model, d); k <- nrow(mo$A0); p <- length(mo$A); tp <- true_parent_sets(mo)
      X <- scale(simulate_svar(mo, pl$n), scale = FALSE)
      screens <- list(none = NULL, `t5` = cig_estimate(X, p, "GMTS-ua", 0.05), SIN = cig_estimate(X, p, "SIN", 0.05), ANW = cig_estimate(X, p, "ANW"), oracle = true_cig(mo))
      for (sn in names(screens)) for (g in if (sn == "none") c(0, 0.5) else 0) {
        f <- dag_full(X, p, screens[[sn]], ebic_gamma = g); dc <- dag_compare(f$parents, tp, k, p)
        rows <- rbind(rows, data.frame(model = pl$model, n = pl$n, rep = r, screen = sn, gamma = g, equiv = dc[["equiv"]], errors = dc[["cc_FP"]] + dc[["cc_FN"]] + dc[["cl_FP"]] + dc[["cl_FN"]],
          missed_true = dc[["cc_FN"]] + dc[["cl_FN"]])) } }
    rows }
  res <- do.call(rbind, mclapply(seq_len(nrow(plan)), one, mc.cores = cores, mc.preschedule = FALSE))
  write.csv(res, file.path(out, "search.csv"), row.names = FALSE)
  print(aggregate(cbind(equiv, errors) ~ model + n + screen + gamma, res, mean), digits = 3)
}
