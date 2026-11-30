# r7_split_050.R -- Table 1 (R7 and Model 1) rerun with gmsvar 0.5.0 on the series of dag_sim.R (tags x1, x2): class recovery and
# skeleton errors split into contemporaneous and lag-to-current cells, for BIC, extended BIC and the oracle graph (BIC).
# Run from archive/ (it sources R/dag_sim.R): cd archive; Rscript ../revision/scripts/r7_split_050.R
source("R/dag_sim.R"); suppressPackageStartupMessages(library(gmsvar))
cell <- function(mname, n, reps, seed = 2026) { ds <- design_set(mname); m <- ds[[1]]; k <- nrow(m$A0); p <- length(m$A); mm <- k * (p + 1)
  trd <- lapply(ds, function(d) { T0 <- true_cig(d)$T; list(tp = true_parents(d), Eor = T0 | t(T0)) })
  set.seed(as.integer((seed + 7 + 7919 * MODEL_ID[[mname]] + 31 * n) %% 2147483000)); out <- NULL
  for (r in seq_len(reps)) { i_ <- design_idx(ds, r); m <- ds[[i_]]; tp <- trd[[i_]]$tp; X <- simulate_svar(m, n)
    for (mt in c("BIC", "EBIC", "ORACLE")) { fit <- gmsvar:::learn_dag(X, p, k, if (mt == "ORACLE") trd[[i_]]$Eor else NULL, ebic_gamma = if (mt == "EBIC") 0.5 else 0)
      a <- dag_metrics(fit$parents, tp, k, mm); out <- rbind(out, data.frame(model = mname, n = n, rep = r, method = mt, equiv = a[["equiv"]], cc = a[["cc_FP"]] + a[["cc_FN"]], cl = a[["cl_FP"]] + a[["cl_FN"]])) } }
  out }
plan <- c(lapply(c(100, 200, 500, 2000), function(n) list("M1", n, 200)), lapply(c(200, 500, 2000, 10000), function(n) list("R7", n, 100)))
res <- do.call(rbind, parallel::mclapply(plan, function(a) cell(a[[1]], a[[2]], a[[3]]), mc.cores = 2))
write.csv(res, "../revision/results/r7_split_050.csv", row.names = FALSE)
print(aggregate(cbind(equiv, cc, cl, tot = cc + cl) ~ method + n + model, res, mean), digits = 3)
