# tsboss_compare.R -- TS-BOSS (Castillo Mansilla and Ninad 2026, github.com/irenecastillo/TS-BOSS, commit d0cf643) against our search
# on identical window matrices, true (R7, k=20) or Table-6 (dense lags, p=3) lag orders.
# Usage: Rscript tsboss_compare.R export   -> results/tsboss/series/*.csv (window rows, columns in TS-BOSS order: oldest lag ... current) + results/tsboss/meta.csv
#        TSBOSS_SRC=/path/to/TS-BOSS/src python scripts/tsboss_run.py [prefix]  -> results/tsboss/tsboss_fits.jsonl
#        Rscript tsboss_compare.R evaluate -> results/tsboss/compare_rows_<sets>.csv, printed summary
suppressPackageStartupMessages(library(gmsvar)); stopifnot(packageVersion("gmsvar") == "0.5.0")
mode <- commandArgs(TRUE)[1]; base <- "results/tsboss"; dir.create(file.path(base, "series"), recursive = TRUE, showWarnings = FALSE)
dens <- function(d, vname = "dens28") { k <- 7; p <- 3; vi <- 20L + match(vname, sprintf("dens%02d", seq(0, 42, 7)))
  b <- random_svar(k, p, seed = 7000 + d, parents = 1.5, off1 = 12, off2 = 9); set.seed(880000 + 100 * vi + d); Z <- matrix(0, k, k); maxroot <- 0.9
  sg <- function(n) sample(c(-1, 1), n, TRUE); offd <- setdiff(seq_len(k * k), seq(1, k * k, by = k + 1))
  nd <- as.integer(substr(vname, 5, 6)); A1 <- diag(runif(k, .35, .6)); if (nd > 0) { idx <- sample(offd, nd); A1[idx] <- sg(nd) * runif(nd, .15, .35) }; b$A <- list(A1, Z, Z)
  repeat { if (gmsvar:::max_modulus_root_inv(b) < maxroot) break; b$A <- lapply(b$A, function(a) a * 0.9) }; b }
jobs <- rbind(
  expand.grid(set = "R7", d = 1:20, n = c(500, 2000), r = 1:5, stringsAsFactors = FALSE),
  expand.grid(set = "dens28", d = 1:20, n = c(500, 2000), r = 1:5, stringsAsFactors = FALSE),
  expand.grid(set = "k20", d = 1:18, n = c(300, 1000, 3000), r = 1, stringsAsFactors = FALSE))
jobs$id <- sprintf("%s_d%02d_n%d_r%d", jobs$set, jobs$d, jobs$n, jobs$r)
gen <- function(j) {
  if (j$set == "R7") { k <- 7; p <- 3; mo <- random_svar(k, p, seed = 7000 + j$d, parents = 1.5, off1 = 12, off2 = 9); set.seed(990000 + 100 * j$d + 10 * j$r + j$n) }
  else if (j$set == "dens28") { k <- 7; p <- 3; mo <- dens(j$d); set.seed(991000 + 100 * j$d + 10 * j$r + j$n) }
  else { k <- 20; p <- 2; ns <- c(300, 1000, 3000); mo <- random_svar(k, 2, seed = 1000 * k + j$d); set.seed(77000 + 100 * j$d + match(j$n, ns) + 10 * k) }   # Table 4 series
  Y <- scale(simulate_svar(mo, j$n), scale = FALSE); list(k = k, p = p, mo = mo, Y = Y, G = window_matrix(Y, p)) }
ts_cols <- function(k, p) unlist(lapply(p:0, function(l) l * k + 1:k))   # TS-BOSS column t -> our window index
if (mode == "export") { meta <- NULL
  for (q in seq_len(nrow(jobs))) { j <- jobs[q, ]; g <- gen(j); N <- nrow(g$G); m <- ncol(g$G)
    write.table(g$G[, ts_cols(g$k, g$p)], file.path(base, "series", paste0(j$id, ".csv")), sep = ",", row.names = FALSE, col.names = FALSE)
    meta <- rbind(meta, data.frame(id = j$id, k = g$k, p = g$p, N = N, m = m, pd_bic = 2, pd_ebic = 2 * (log(N) + 2 * 0.5 * log(m - 1)) / log(N))) }
  write.csv(meta, file.path(base, "meta.csv"), row.names = FALSE); cat("exported", nrow(meta), "series\n") }
if (mode == "evaluate") { suppressPackageStartupMessages(library(jsonlite)); sets <- commandArgs(TRUE)[-1]; if (length(sets)) jobs <- jobs[jobs$set %in% sets, ]
  fits <- lapply(readLines(file.path(base, "tsboss_fits.jsonl")), fromJSON); names(fits) <- sapply(fits, function(f) paste(f$id, f$penalty))
  adjc <- function(par, k) { A <- matrix(FALSE, k, k); for (i in 1:k) { q <- par[[i]]; q <- q[q <= k]; A[i, q] <- A[q, i] <- TRUE }; A }
  rows <- NULL
  for (q in seq_len(nrow(jobs))) { j <- jobs[q, ]; g <- gen(j); k <- g$k; p <- g$p; m <- k * (p + 1); tp <- true_parent_sets(g$mo); N <- nrow(g$G)
    Sg <- cov(g$G) * (N - 1) / N; tsc <- ts_cols(k, p)
    score <- function(par, gam) { pen <- log(N) + 2 * gam * log(m - 1); sum(sapply(1:k, function(i) { P <- par[[i]]; r <- if (length(P)) Sg[i, i] - sum(Sg[P, i] * solve(Sg[P, P, drop = FALSE], Sg[P, i])) else Sg[i, i]; N * log(r) + length(P) * pen })) }
    dt <- gmsvar:::cpdag_cc(tp, k, m); At <- adjc(tp, k); ut <- upper.tri(At)
    for (gam in c(0, 0.5)) {
      t0 <- proc.time()[["elapsed"]]
      ours <- if (k <= 10) gmsvar:::learn_dag(NULL, p, k, NULL, ebic_gamma = gam, G = g$G)$parents else gmsvar:::learn_dag_heur(NULL, p, k, NULL, restarts = 3, ebic_gamma = gam, G = g$G)$parents
      t_ours <- proc.time()[["elapsed"]] - t0
      f <- fits[[paste(j$id, if (gam == 0) "BIC" else "EBIC")]]
      tsb <- lapply(1:k, function(i) { P <- f$parents[[as.character(p * k + i - 1)]]; sort(tsc[unlist(P) + 1]) })
      for (meth in c("ours", "TS-BOSS")) { par <- if (meth == "ours") ours else tsb; dc <- dag_compare(par, tp, k, p); de <- gmsvar:::cpdag_cc(par, k, m)
        A <- adjc(par, k); rep_arrows <- sum(de[1:k, 1:k] & A); rep_correct <- sum(de[1:k, 1:k] & dt[1:k, 1:k] & A)
        rows <- rbind(rows, data.frame(set = j$set, d = j$d, n = j$n, r = j$r, penalty = if (gam == 0) "BIC" else "EBIC", method = meth,
          errors = dc[["cc_FP"]] + dc[["cc_FN"]] + dc[["cl_FP"]] + dc[["cl_FN"]], cc_err = sum(xor(A, At)[ut]),
          true_comp = sum(dt[1:k, 1:k]), recall = sum(de[1:k, 1:k] & dt[1:k, 1:k] & A), reported = rep_arrows, correct = rep_correct,
          score_minus_true = score(par, gam) - score(tp, gam), seconds = if (meth == "ours") t_ours else f$seconds)) } } }
  write.csv(rows, file.path(base, paste0("compare_rows_", paste(sets, collapse = "_"), ".csv")), row.names = FALSE)
  s <- aggregate(cbind(errors, cc_err, true_comp, recall, reported, correct, score_minus_true, seconds) ~ set + n + penalty + method, rows, mean)
  s$recall_pct <- round(100 * s$recall / s$true_comp); s$precision_pct <- round(100 * s$correct / s$reported); print(s, digits = 3)
  # paired differences in errors and score, ours minus TS-BOSS
  w <- reshape(rows[, c("set", "d", "n", "r", "penalty", "method", "errors", "score_minus_true")], idvar = c("set", "d", "n", "r", "penalty"), timevar = "method", direction = "wide")
  w$de <- w$errors.ours - w$`errors.TS-BOSS`; w$ds <- w$score_minus_true.ours - w$`score_minus_true.TS-BOSS`
  print(do.call(rbind, lapply(split(w, list(w$set, w$n, w$penalty), drop = TRUE), function(x) data.frame(set = x$set[1], n = x$n[1], pen = x$penalty[1], diff_err = mean(x$de), se = sd(x$de) / sqrt(nrow(x)),
    ours_lower_score = mean(x$ds < -1e-6), equal_score = mean(abs(x$ds) <= 1e-6), tsboss_lower_score = mean(x$ds > 1e-6)))), digits = 3) }
