# check_best_subset.R -- backward elimination (the node step of gmsvar 0.4.0) against exhaustive best-subset
# selection (leaps, branch and bound) inside the same dynamic programme over orderings, on the series of the
# DAG study (Model 1 and R7, unscreened, BIC and extended BIC with gamma = 0.5).
source("R/dag_sim.R"); suppressPackageStartupMessages({library(gmsvar); library(leaps)})

# exact node problem: min over P subset of cand of N log(RSS(P)/N) + |P| pen  (intercept included, as in the window covariance)
bs_node <- function(G, i, cand, pen) {
  N <- nrow(G); y <- G[, i]; r0 <- sum((y - mean(y))^2)
  if (length(cand) == 0) return(list(par = integer(0), score = N * log(r0 / N)))
  if (length(cand) == 1) {
    r1 <- sum(lm.fit(cbind(1, G[, cand]), y)$residuals^2)
    s <- c(N * log(r0 / N), N * log(r1 / N) + pen)
    return(if (s[2] < s[1]) list(par = cand, score = s[2]) else list(par = integer(0), score = s[1]))
  }
  rs <- regsubsets(x = G[, cand, drop = FALSE], y = y, nvmax = length(cand), method = "exhaustive", intercept = TRUE, really.big = TRUE)
  ss <- summary(rs); sc <- N * log(ss$rss / N) + seq_along(ss$rss) * pen
  j <- which.min(sc)
  if (N * log(r0 / N) <= sc[j]) return(list(par = integer(0), score = N * log(r0 / N)))
  list(par = sort(cand[ss$which[j, -1]]), score = sc[j])
}
ge_node <- function(G, i, cand, pen) {   # backward elimination, the package routine
  N <- nrow(G); Sg <- cov(G) * (N - 1) / N
  gmsvar:::fast_best_parents(Sg, i, cand, N, pen)
}
# dynamic programme over orderings with a pluggable node routine; also returns node-level comparisons
dp <- function(G, k, pen, node) {
  m <- ncol(G); lagged <- (k + 1):m; memo <- new.env(hash = TRUE)
  score <- function(i, allowed) { cand <- c(allowed, lagged); cand <- cand[cand != i]
    key <- paste0(i, ":", paste(cand, collapse = ",")); v <- memo[[key]]
    if (is.null(v)) { v <- node(G, i, cand, pen); memo[[key]] <- v }; v }
  full <- bitwShiftL(1L, k) - 1L; bs <- numeric(full + 1); bi <- integer(full + 1); bp <- vector("list", full + 1)
  for (U in seq_len(full)) { mem <- which(bitwAnd(U, bitwShiftL(1L, 0:(k - 1))) > 0); best <- Inf
    for (i in mem) { prev <- bitwAnd(U, bitwNot(bitwShiftL(1L, i - 1L)))
      al <- which(bitwAnd(prev, bitwShiftL(1L, 0:(k - 1))) > 0); sc <- score(i, al); tot <- bs[prev + 1] + sc$score
      if (tot < best - 1e-9) { best <- tot; bbi <- i; bbp <- sc$par } }
    bs[U + 1] <- best; bi[U + 1] <- bbi; bp[[U + 1]] <- bbp }
  par <- vector("list", k); U <- full
  while (U > 0) { i <- bi[U + 1]; par[[i]] <- bp[[U + 1]]; U <- bitwAnd(U, bitwNot(bitwShiftL(1L, i - 1L))) }
  list(parents = par, score = bs[full + 1], memo = memo)
}
cell <- function(mname, n, reps, seed = 2026) {
  ds <- design_set(mname); m0 <- ds[[1]]; k <- nrow(m0$A0); p <- length(m0$A)
  set.seed(as.integer((seed + 7 + 7919 * MODEL_ID[[mname]] + 31 * n) %% 2147483000))
  out <- NULL; nodes <- NULL
  for (r in seq_len(reps)) { i_ <- design_idx(ds, r); X <- simulate_svar(ds[[i_]], n); G <- window_mat(X, p)
    tp <- true_parent_sets(ds[[i_]])
    for (g in c(0, 0.5)) { pen <- log(nrow(G)) + 2 * g * log(ncol(G) - 1)
      a <- dp(G, k, pen, ge_node); b <- dp(G, k, pen, bs_node)
      keys <- ls(a$memo); ga <- sapply(keys, function(z) a$memo[[z]]$score); gb <- sapply(keys, function(z) b$memo[[z]]$score)
      sa <- sapply(keys, function(z) paste(a$memo[[z]]$par, collapse = ",")); sb <- sapply(keys, function(z) paste(b$memo[[z]]$par, collapse = ","))
      nodes <- rbind(nodes, data.frame(model = mname, n = n, gamma = g, nodes = length(keys), node_same = sum(sa == sb), node_gap_max = max(ga - gb)))
      ea <- dag_compare(a$parents, tp, k, p); eb <- dag_compare(b$parents, tp, k, p)
      out <- rbind(out, data.frame(model = mname, n = n, r = r, gamma = g,
        same = identical(lapply(a$parents, sort), lapply(b$parents, sort)), dscore = a$score - b$score,
        err_ge = ea[["cc_FP"]] + ea[["cc_FN"]] + ea[["cl_FP"]] + ea[["cl_FN"]], err_bs = eb[["cc_FP"]] + eb[["cc_FN"]] + eb[["cl_FP"]] + eb[["cl_FN"]], cls_ge = ea[["equiv"]], cls_bs = eb[["equiv"]])) } }
  list(out = out, nodes = nodes) }
args <- commandArgs(TRUE); mname <- args[1]; n <- as.numeric(args[2]); reps <- as.integer(args[3])
res <- cell(mname, n, reps)
saveRDS(res, sprintf("results/bs_%s_%d.rds", mname, n))
print(aggregate(cbind(same, dscore, err_ge, err_bs) ~ gamma, res$out, mean)); print(aggregate(cbind(nodes, node_same, node_gap_max) ~ gamma, res$nodes, sum))
