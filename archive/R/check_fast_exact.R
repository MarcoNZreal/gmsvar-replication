# check_fast_exact.R -- the exact BIC search with the fast O(q^3) node routine (gmsvar 0.4.0) against the original routine (R/dag.R, best_parents) on the series of the DAG study.
source("R/dag_sim.R"); suppressPackageStartupMessages(library(gmsvar))
cell <- function(mname, n, reps, seed = 2026) {
  ds <- design_set(mname); m <- ds[[1]]; k <- nrow(m$A0); p <- length(m$A)
  trd <- lapply(ds, function(d) { T0 <- true_cig(d)$T; T0 | t(T0) })
  set.seed(as.integer((seed + 7 + 7919 * MODEL_ID[[mname]] + 31 * n) %% 2147483000))
  out <- NULL
  for (r in seq_len(reps)) { i_ <- design_idx(ds, r); X <- simulate_svar(ds[[i_]], n); S <- cigts_stats(X, p)
    Eg <- select_edges(S, k, p, "GMTS-ua", alpha = 0.05); Eg <- Eg | t(Eg)
    for (E in list(NULL, Eg, trd[[i_]])) {
      t1 <- system.time(a <- learn_dag(X, p, k, E))[3]; t2 <- system.time(b <- gmsvar:::learn_dag(X, p, k, E))[3]
      out <- rbind(out, data.frame(model = mname, n = n, r = r, screen = if (is.null(E)) "none" else if (identical(E, Eg)) "GMTS" else "oracle",
        same = identical(lapply(a$parents, sort), lapply(b$parents, sort)), dscore = b$score - a$score, t_old = t1, t_new = t2)) } }
  out }
plan <- c(lapply(c(100, 200, 500, 2000), function(n) list("M1", n, 200)), lapply(c(200, 500, 2000, 10000), function(n) list("R7", n, 40)))
res <- do.call(rbind, mclapply(plan, function(a) cell(a[[1]], a[[2]], a[[3]]), mc.cores = 2, mc.preschedule = FALSE))
write.csv(res, "results/check_fast_exact.csv", row.names = FALSE)
print(aggregate(cbind(same, dscore, t_old, t_new) ~ screen + model, res, function(x) c(mean = mean(x), max = max(abs(x)))), digits = 3)
cat("fits:", nrow(res), " identical parent sets:", sum(res$same), "\n")
