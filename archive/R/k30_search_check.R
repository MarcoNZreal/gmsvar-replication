# k30_search_check.R -- is the unscreened k = 30 search limited by the optimiser or by the BIC itself?
# For each design and n: BIC of the true DAG (OLS fit of the true parent sets) vs BIC of the DAG found by the heuristic (greedy start + insertion local search, no restarts), unscreened and with the ANW screen.
suppressPackageStartupMessages({library(gmsvar); library(parallel)})
k <- 30; ns <- c(300, 1000, 3000)
one <- function(job) { d <- job$d; n <- job$n; f_out <- sprintf("results/k30chk/%d_%d.csv", d, n); if (file.exists(f_out)) return(NULL)
  m <- random_svar(k, 2, seed = 30000 + d); tp <- true_parent_sets(m); set.seed(31000 + 10 * d + match(n, ns)); Y <- scale(simulate_svar(m, n), scale = FALSE)
  G <- gmsvar:::window_mat(Y, 2); nv <- nrow(G); Sg <- cov(G) * (nv - 1) / nv
  sc <- function(par) sum(sapply(1:k, function(i) { P <- par[[i]]; r <- if (length(P)) Sg[i, i] - sum(Sg[P, i] * solve(Sg[P, P, drop = FALSE], Sg[P, i])) else Sg[i, i]; nv * log(r) + length(P) * log(nv) }))
  err <- function(par) { dd <- dag_compare(par, tp, k, 2); dd[["cc_FP"]] + dd[["cc_FN"]] + dd[["cl_FP"]] + dd[["cl_FN"]] }
  fu <- gmsvar:::learn_dag_heur(Y, 2, k, NULL, restarts = 0); E <- gmsvar::cig_screen(Y, 2, "ANW"); fa <- gmsvar:::learn_dag_heur(Y, 2, k, E, restarts = 0)
  write.csv(data.frame(design = d, n = n, bic_true = sc(tp), bic_none = sc(fu$parents), bic_anw = sc(fa$parents), err_true = 0, err_none = err(fu$parents), err_anw = err(fa$parents)), f_out, row.names = FALSE); NULL }
dir.create("results/k30chk", showWarnings = FALSE)
jobs <- expand.grid(n = ns, d = 1:6); jobs <- split(jobs, seq_len(nrow(jobs)))
invisible(mclapply(jobs, function(j) one(as.list(j)), mc.cores = 2, mc.preschedule = FALSE))
res <- do.call(rbind, lapply(list.files("results/k30chk", full.names = TRUE), read.csv)); write.csv(res, "results/k30_search_check.csv", row.names = FALSE)
res$gap_none <- res$bic_none - res$bic_true; res$gap_anw <- res$bic_anw - res$bic_true
print(aggregate(cbind(gap_none, gap_anw, err_none, err_anw) ~ n, res, mean)); print(aggregate(gap_none < 0 ~ n, res, sum))
