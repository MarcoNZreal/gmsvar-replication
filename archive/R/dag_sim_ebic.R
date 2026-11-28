# dag_sim_ebic.R -- the DAG-step cells of Table tab_dag_x (M1, R7) and tab_k15 rerun with the extended BIC (gamma = 0.5) on the same series
# (same seeds as dag_sim.R tags x1, x2, k15). Methods: FULL (BIC, local code, to check that the series are reproduced), EBIC, EBIC-ORACLE.
# Usage (from gm_R/): Rscript R/dag_sim_ebic.R x1|x2|k15
source("R/dag_sim.R")
suppressPackageStartupMessages(library(gmsvar))
ebic_cell <- function(mname, n, reps, methods, seed = 2026) {
  ds <- design_set(mname); m <- ds[[1]]; k <- nrow(m$A0); p <- length(m$A); mm <- k * (p + 1)
  trd <- lapply(ds, function(d) { T0 <- true_cig(d)$T; list(tp = true_parents(d), Eor = T0 | t(T0)) })
  set.seed(as.integer((seed + 7 + 7919 * MODEL_ID[[mname]] + 31 * n) %% 2147483000))
  acc <- lapply(methods, function(x) matrix(0, reps, length(KEYS), dimnames = list(NULL, KEYS))); names(acc) <- methods; tim <- setNames(numeric(length(methods)), methods)
  for (r in seq_len(reps)) {
    i_ <- design_idx(ds, r); m <- ds[[i_]]; tp <- trd[[i_]]$tp; Eor <- trd[[i_]]$Eor
    X <- simulate_svar(m, n); S <- cigts_stats(X, p)
    for (mt in methods) { t0 <- proc.time()[["elapsed"]]
      fit <- switch(mt, FULL = (if (k <= 7) learn_dag else learn_dag_heur)(X, p, k, NULL),
                    EBIC = if (k <= 7) gmsvar:::learn_dag(X, p, k, NULL, ebic_gamma = 0.5) else gmsvar:::learn_dag_heur(X, p, k, NULL, ebic_gamma = 0.5),
                    `EBIC-ORACLE` = if (k <= 7) gmsvar:::learn_dag(X, p, k, Eor, ebic_gamma = 0.5) else gmsvar:::learn_dag_heur(X, p, k, Eor, ebic_gamma = 0.5))
      tim[mt] <- tim[mt] + proc.time()[["elapsed"]] - t0
      acc[[mt]][r, ] <- dag_metrics(fit$parents, tp, k, mm)[KEYS] } }
  do.call(rbind, lapply(methods, function(mt) { a <- acc[[mt]]
    data.frame(model = mname, n = n, reps = reps, method = mt, equiv = mean(a[, "equiv"]), SHD_skel = mean(a[, "cc_FP"] + a[, "cc_FN"] + a[, "cl_FP"] + a[, "cl_FN"]), sec_per_fit = tim[[mt]] / reps) }))
}
tag <- commandArgs(TRUE)[1]; plan <- list(); add <- function(mn, n, reps, meth) plan[[length(plan) + 1]] <<- list(mn, n, reps, meth)
if (tag == "x1") for (n in c(100, 200, 500, 2000)) add("M1", n, 200, c("FULL", "EBIC", "EBIC-ORACLE"))
if (tag == "x2") for (n in c(200, 500, 2000, 10000)) add("R7", n, 100, c("EBIC", "EBIC-ORACLE"))
if (tag == "k15") for (n in c(300, 1000, 3000, 10000)) add("K15", n, 60, c("EBIC", "EBIC-ORACLE"))
res <- mclapply(plan, function(a) { f <- sprintf("results/dagebic_%s_%s_n%d.csv", tag, a[[1]], a[[2]]); if (file.exists(f)) return(read.csv(f))
  o <- ebic_cell(a[[1]], a[[2]], a[[3]], a[[4]]); write.csv(o, f, row.names = FALSE); o }, mc.cores = 2, mc.preschedule = FALSE)
print(do.call(rbind, res))
