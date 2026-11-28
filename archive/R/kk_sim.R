# kk_sim.R -- k = 20/50 (generalised from k30_sim.R): random SVAR(2) designs, unscreened heuristic search against screened searches, all with the BIC
# (ebic_gamma = 0 is set explicitly: the default penalty of gmsvar() is the extended BIC from version 0.4.0, and Tables S4 and Supplement S5 report the BIC).
# Usage (from gm_R/): Rscript R/kk_sim.R k R 'n1,n2' 'variant1,variant2'; optional 5th argument: restarts (default 3); each (design, n, variant) job writes results/k<k>v/<r>_<n>_<variant>.csv (restartable); kk_collect.R aggregates.
suppressPackageStartupMessages({library(gmsvar); library(parallel)})
args <- commandArgs(TRUE); k <- as.integer(args[1]); R <- as.integer(args[2]); ns <- as.numeric(strsplit(args[3], ",")[[1]]); p <- 2
nrs <- if (length(args) >= 5) as.integer(args[5]) else 3L   # restarts of the heuristic (0 = greedy start + local search only)
odir <- sprintf("results/k%dv", k); dir.create(odir, showWarnings = FALSE)
allv <- list(none = list("none", 0.05), `GMTS .05` = list("GMTS-ua", 0.05), `GMTS .3` = list("GMTS-ua", 0.3), BIC = list("BIC", 0.05),
                 SIN = list("SIN", 0.05), AGL = list("AGL", 0.05), ANW = list("ANW", 0.05))
variants <- allv[strsplit(args[4], ",")[[1]]]
one <- function(job) {
  r <- job$r; n <- job$n; v <- as.character(job$v); f_out <- sprintf("%s/%d_%d_%s.csv", odir, r, n, gsub("[ .]", "", v)); if (file.exists(f_out)) return(NULL)
  m <- random_svar(k, p, seed = 1000 * k + r); tp <- true_parent_sets(m)
  set.seed(1000 * k + 1000 + 10 * r + match(n, ns)); Y <- simulate_svar(m, n)
  V <- variants[[v]]; tm <- system.time(f <- tryCatch(gmsvar(Y, p = p, screen = V[[1]], alpha = V[[2]], search = "heuristic", restarts = nrs, ebic_gamma = 0), error = function(e) NULL))[3]
  if (is.null(f)) return(NULL)
  d <- dag_compare(f$parents, tp, k, p); ncig <- if (is.null(f$cig)) NA else sum(f$cig[upper.tri(f$cig)])
  out <- data.frame(design = r, n = n, variant = v, secs = tm, cc_err = d[["cc_FP"]] + d[["cc_FN"]], cl_err = d[["cl_FP"]] + d[["cl_FN"]],
                    cc_FN = d[["cc_FN"]], cl_FN = d[["cl_FN"]], cig_edges = ncig, true_cc = d[["cc_TP"]] + d[["cc_FN"]], true_cl = d[["cl_TP"]] + d[["cl_FN"]], row.names = NULL)
  write.csv(out, f_out, row.names = FALSE); NULL
}
jobs <- expand.grid(n = ns, r = seq_len(R), v = names(variants), stringsAsFactors = FALSE); jobs <- jobs[order(jobs$r, jobs$n), ]; jobs <- split(jobs, seq_len(nrow(jobs)))
invisible(mclapply(jobs, function(j) one(as.list(j)), mc.cores = 2, mc.preschedule = FALSE))
