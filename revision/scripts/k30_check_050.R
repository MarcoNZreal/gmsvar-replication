# k30_check_050.R -- k30_search_check.R with gmsvar 0.5.0: BIC of the true DAG against the BIC of the DAG found by the local search, without restarts and with three.
suppressPackageStartupMessages({library(gmsvar); library(parallel)}); stopifnot(packageVersion("gmsvar") == "0.5.0"); k <- 30; ns <- c(300, 1000, 3000)
one <- function(job) { d <- job$d; n <- job$n; f_out <- sprintf("results/k30chk/%d_%d.csv", d, n); if (file.exists(f_out)) return(NULL)
  m <- random_svar(k, 2, seed = 30000 + d); tp <- true_parent_sets(m); set.seed(31000 + 10 * d + match(n, ns)); Y <- scale(simulate_svar(m, n), scale = FALSE)
  G <- gmsvar:::window_mat(Y, 2); nv <- nrow(G); Sg <- cov(G) * (nv - 1) / nv
  sc <- function(par) sum(sapply(1:k, function(i) { P <- par[[i]]; r <- if (length(P)) Sg[i, i] - sum(Sg[P, i] * solve(Sg[P, P, drop = FALSE], Sg[P, i])) else Sg[i, i]; nv * log(r) + length(P) * log(nv) }))
  err <- function(par) { dd <- dag_compare(par, tp, k, 2); dd[["cc_FP"]] + dd[["cc_FN"]] + dd[["cl_FP"]] + dd[["cl_FN"]] }
  f0 <- gmsvar:::learn_dag_heur(Y, 2, k, NULL, restarts = 0); f3 <- gmsvar:::learn_dag_heur(Y, 2, k, NULL, restarts = 3)
  write.csv(data.frame(design = d, n = n, bic_true = sc(tp), bic_r0 = sc(f0$parents), bic_r3 = sc(f3$parents), err_r0 = err(f0$parents), err_r3 = err(f3$parents)), f_out, row.names = FALSE); NULL }
jobs <- expand.grid(n = ns, d = 1:6); invisible(mclapply(split(jobs, seq_len(nrow(jobs))), function(j) one(as.list(j)), mc.cores = 1))
