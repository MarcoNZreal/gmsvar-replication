# k50_restarts.R -- k = 50, n = 1000, extended BIC: ordering search with the package default of three restarts against
# arc-wise iterated hill climbing given the same time.  Usage: Rscript k50_restarts.R 1,3,5   -> out/k50r/K50_<d>.csv
source("scripts/arcsearch.R"); src <- readLines("scripts/crossed.R"); eval(parse(text = src[grep("^perturb <-", src):(grep("^one <-", src) - 1)]))
for (d in as.integer(strsplit(commandArgs(TRUE)[1], ",")[[1]])) { f_out <- sprintf("results/k50r/K50_%d.csv", d); if (file.exists(f_out)) next
  mo <- random_svar(50, 2, seed = 50000 + d); tp <- true_parent_sets(mo); set.seed(77000 + 100 * d + 1 + 500); Y <- scale(simulate_svar(mo, 1000), scale = FALSE); W <- win_cov(Y, 2); g <- 0.5; pen <- log(W$nv) + 2 * g * log(W$m - 1)
  row <- function(meth, par, secs) { dd <- dag_compare(par, tp, 50, 2); data.frame(design = d, method = meth, score = total_score(W$S, W$nv, par, pen), score_truth = total_score(W$S, W$nv, tp, pen),
    cc_FP = dd[["cc_FP"]], cc_FN = dd[["cc_FN"]], cl_FP = dd[["cl_FP"]], cl_FN = dd[["cl_FN"]], or_right = dd[["or_right"]], or_comp = dd[["or_comp"]], secs = secs) }
  t_o <- system.time(o <- gmsvar:::learn_dag_heur(Y, 2, 50, NULL, restarts = 3, ebic_gamma = g))[3]
  t_a <- system.time(il <- ils(W$S, W$nv, 50, pen, t_o, 1000 * d + 7))[3]
  write.csv(rbind(row("ordering, 3 restarts", o$parents, t_o), row("arc: iterated hill climbing, equal time", il$parents, t_a)), f_out, row.names = FALSE) }
