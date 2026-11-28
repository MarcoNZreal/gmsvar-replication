# gamma_small.R -- sensitivity of the extended BIC to gamma (0, 0.25, 0.5, 0.75, 1) on the series of the DAG study (same seeds as dag_sim.R x1, x2, k15).
source("R/dag_sim.R"); suppressPackageStartupMessages(library(gmsvar))
G <- c(0, 0.25, 0.5, 0.75, 1)
gcell <- function(mname, n, reps, seed = 2026) {
  ds <- design_set(mname); m <- ds[[1]]; k <- nrow(m$A0); p <- length(m$A); mm <- k * (p + 1)
  tps <- lapply(ds, true_parents); set.seed(as.integer((seed + 7 + 7919 * MODEL_ID[[mname]] + 31 * n) %% 2147483000)); out <- NULL
  for (r in seq_len(reps)) { i_ <- design_idx(ds, r); X <- simulate_svar(ds[[i_]], n); invisible(cigts_stats(X, p))
    for (g in G) { fit <- if (k <= 7) gmsvar:::learn_dag(X, p, k, NULL, ebic_gamma = g) else gmsvar:::learn_dag_heur(X, p, k, NULL, ebic_gamma = g)
      d <- dag_metrics(fit$parents, tps[[i_]], k, mm)
      out <- rbind(out, data.frame(model = mname, n = n, r = r, gamma = g, equiv = d[["equiv"]], skel = d[["cc_FP"]] + d[["cc_FN"]] + d[["cl_FP"]] + d[["cl_FN"]])) } }
  out }
plan <- c(lapply(c(100, 200, 500, 2000), function(n) list("M1", n, 200)), lapply(c(200, 500, 2000, 10000), function(n) list("R7", n, 100)), lapply(c(300, 1000, 3000, 10000), function(n) list("K15", n, 60)))
res <- mclapply(plan, function(a) { f <- sprintf("results/gamma_%s_n%d.csv", a[[1]], a[[2]]); if (file.exists(f)) return(read.csv(f)); o <- gcell(a[[1]], a[[2]], a[[3]]); write.csv(o, f, row.names = FALSE); o }, mc.cores = 2, mc.preschedule = FALSE)
