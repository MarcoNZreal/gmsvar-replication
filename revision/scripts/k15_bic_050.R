# k15_bic_050.R -- the BIC cells of the k = 15 design (no restriction, and true moral graph) rerun with gmsvar 0.5.0 on the series of dag_sim.R tag k15.
# Run from the archive/ directory (it sources R/dag_sim.R there); writes ../revision/results/k15_050/.
source("R/dag_sim.R"); suppressPackageStartupMessages(library(gmsvar)); stopifnot(packageVersion("gmsvar") == "0.5.0")
cell <- function(n, reps = 60, seed = 2026) { mname <- "K15"; ds <- design_set(mname); m <- ds[[1]]; k <- nrow(m$A0); p <- length(m$A); mm <- k * (p + 1)
  trd <- lapply(ds, function(d) { T0 <- true_cig(d)$T; list(tp = true_parents(d), Eor = T0 | t(T0)) })
  set.seed(as.integer((seed + 7 + 7919 * MODEL_ID[[mname]] + 31 * n) %% 2147483000)); out <- NULL
  for (r in seq_len(reps)) { i_ <- design_idx(ds, r); m <- ds[[i_]]; tp <- trd[[i_]]$tp; X <- simulate_svar(m, n)
    for (mt in c("BIC", "BIC-ORACLE")) { t0 <- proc.time()[["elapsed"]]; fit <- gmsvar:::learn_dag_heur(X, p, k, if (mt == "BIC") NULL else trd[[i_]]$Eor, ebic_gamma = 0); s <- proc.time()[["elapsed"]] - t0
      a <- dag_metrics(fit$parents, tp, k, mm); out <- rbind(out, data.frame(n = n, rep = r, method = mt, equiv = a[["equiv"]], err = a[["cc_FP"]] + a[["cc_FN"]] + a[["cl_FP"]] + a[["cl_FN"]], sec = s)) } }
  write.csv(out, sprintf("../revision/results/k15_050/n%d.csv", n), row.names = FALSE); out }
invisible(parallel::mclapply(c(300, 1000, 3000, 10000), cell, mc.cores = 2, mc.preschedule = FALSE))
