# gamma_large.R -- gamma = 0.25 and 0.75 on the series of ebic_sim.R / ebic_more.R (k = 20, 25, 30, 50), for the sensitivity analysis.
# Original header of ebic_sim.R:
# extended BIC (per-parent penalty log N + 2 gamma log(m - 1)) against the ANW screen, heuristic search (greedy start + local search, no restarts) for all variants.
# Usage (from gm_R/): Rscript R/ebic_sim.R ; restartable, one file per (family, design, n, variant) in results/ebic/.
suppressPackageStartupMessages({library(gmsvar); library(parallel)})
dir.create("results/ebic", showWarnings = FALSE)
fams <- list(K20 = list(k = 20, p = 2, D = 1:18, ns = c(300, 1000, 3000), mk = function(d) random_svar(20, 2, seed = 20000 + d)),
             K25 = list(k = 25, p = 2, D = 1:12, ns = c(300, 1000, 3000), mk = function(d) random_svar(25, 2, seed = 25000 + d)),
             K30 = list(k = 30, p = 2, D = 1:6, ns = c(300, 1000, 3000), mk = function(d) random_svar(30, 2, seed = 30000 + d)),
             K50 = list(k = 50, p = 2, D = 1:12, ns = 1000, mk = function(d) random_svar(50, 2, seed = 50000 + d)))
variants <- list(`EBIC.25` = list(FALSE, 0.25), `EBIC.75` = list(FALSE, 0.75))
one <- function(j) {
  F <- fams[[j$fam]]; f_out <- sprintf("results/ebic/%s_%d_%d_%s.csv", j$fam, j$d, j$n, gsub("[+.]", "", j$v)); if (file.exists(f_out)) return(NULL)
  m <- F$mk(j$d); tp <- true_parent_sets(m); set.seed(77000 + 100 * j$d + match(j$n, F$ns) + 10 * F$k); Y <- scale(simulate_svar(m, j$n), scale = FALSE)
  V <- variants[[j$v]]
  tm <- system.time({ E <- if (V[[1]]) cig_screen(Y, F$p, "ANW") else NULL; fit <- gmsvar:::learn_dag_heur(Y, F$p, F$k, E, restarts = 0, ebic_gamma = V[[2]]) })[3]
  dd <- dag_compare(fit$parents, tp, F$k, F$p)
  write.csv(data.frame(fam = j$fam, k = F$k, design = j$d, n = j$n, variant = j$v, secs = tm, cc_err = dd[["cc_FP"]] + dd[["cc_FN"]], cl_err = dd[["cl_FP"]] + dd[["cl_FN"]],
                       cc_FN = dd[["cc_FN"]], cl_FN = dd[["cl_FN"]], true_cc = dd[["cc_TP"]] + dd[["cc_FN"]], true_cl = dd[["cl_TP"]] + dd[["cl_FN"]]), f_out, row.names = FALSE); NULL }
jobs <- do.call(rbind, lapply(names(fams), function(fn) expand.grid(fam = fn, d = fams[[fn]]$D, n = fams[[fn]]$ns, v = names(variants), stringsAsFactors = FALSE)))
jobs <- jobs[order(-match(jobs$fam, names(fams)), jobs$v != "EBIC.25", jobs$d), ]   # slowest (k = 50, BIC) first
invisible(mclapply(split(jobs, seq_len(nrow(jobs))), function(j) one(as.list(j)), mc.cores = 2, mc.preschedule = FALSE))
