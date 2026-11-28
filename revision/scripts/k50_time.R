source("scripts/arcsearch.R")
d <- 1; mo <- random_svar(50, 2, seed = 50000 + d); tp <- true_parent_sets(mo); set.seed(77000 + 100 * d + 1 + 500); Y <- scale(simulate_svar(mo, 1000), scale = FALSE); W <- win_cov(Y, 2); pen <- log(W$nv) + log(W$m - 1)
t <- system.time(o <- gmsvar:::learn_dag_heur(Y, 2, 50, NULL, restarts = 3, ebic_gamma = 0.5))[3]; dd <- dag_compare(o$parents, tp, 50, 2)
cat("secs", t, "err", dd[["cc_FP"]] + dd[["cc_FN"]] + dd[["cl_FP"]] + dd[["cl_FN"]], "gap", total_score(W$S, W$nv, o$parents, pen) - total_score(W$S, W$nv, tp, pen), "\n")
