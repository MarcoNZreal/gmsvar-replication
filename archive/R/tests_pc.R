source("R/gm.R"); source("R/dag.R"); source("R/pc_ts.R")
for (mn in c("M1", "R7")) for (n in c(1000, 20000)) {
  m <- get_model(mn); k <- nrow(m$A0); p <- length(m$A); tp <- true_parents(m); mm <- k * (p + 1)
  R <- if (mn == "M1") 30 else 5; eq <- 0; shd <- 0; t0 <- proc.time()[[3]]
  for (r in 1:R) { X <- simulate_svar(m, n); f <- pc_ts(X, p, k, 0.01)
    mt <- dag_metrics(f$parents, tp, k, mm); eq <- eq + mt[["equiv"]]; shd <- shd + mt[["cc_FP"]] + mt[["cc_FN"]] + mt[["cl_FP"]] + mt[["cl_FN"]] }
  cat(sprintf("PC-ts alpha=.01 %s n=%d: class recovered %d/%d, mean skeleton errors %.2f, %.1fs/fit\n", mn, n, eq, R, shd / R, (proc.time()[[3]] - t0) / R))
}
