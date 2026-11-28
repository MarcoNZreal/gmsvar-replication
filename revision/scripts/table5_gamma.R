# table5_gamma.R -- gamma = 0.25, 0.75, 1 on the series of Table 4, three restarts, gmsvar 0.5.0 (gamma = 0 and 0.5 are in table4_050_r3.csv).
# Same designs, series and call as ebic_sim.R / ebic_more.R of the archive; only the package version and the number of restarts change.
# Usage: Rscript table4_050.R <restarts> <families, e.g. K20,K25,K30,K50>   -> out/t4/r<restarts>/<fam>_<d>_<n>_<variant>.csv (restartable)
suppressPackageStartupMessages({library(gmsvar); library(parallel)}); stopifnot(packageVersion("gmsvar") == "0.5.0")
a <- commandArgs(TRUE); nrs <- as.integer(a[1]); want <- strsplit(a[2], ",")[[1]]; odir <- sprintf("results/t5/r%d", nrs); dir.create(odir, showWarnings = FALSE, recursive = TRUE)
fams <- list(K20 = list(k = 20, D = 1:18, ns = c(300, 1000, 3000)), K25 = list(k = 25, D = 1:12, ns = c(300, 1000, 3000)),
             K30 = list(k = 30, D = 1:6, ns = c(300, 1000, 3000)), K50 = list(k = 50, D = 1:12, ns = 1000))[want]
variants <- list(G025 = list(FALSE, 0.25), G075 = list(FALSE, 0.75), G1 = list(FALSE, 1))
one <- function(j) { F <- fams[[j$fam]]; f_out <- sprintf("%s/%s_%d_%d_%s.csv", odir, j$fam, j$d, j$n, gsub("[.]", "", j$v)); if (file.exists(f_out)) return(NULL)
  m <- random_svar(F$k, 2, seed = 1000 * F$k + j$d); tp <- true_parent_sets(m); set.seed(77000 + 100 * j$d + match(j$n, F$ns) + 10 * F$k); Y <- scale(simulate_svar(m, j$n), scale = FALSE)
  V <- variants[[j$v]]
  tm <- system.time({ E <- if (V[[1]]) cig_screen(Y, 2, "ANW") else NULL; fit <- gmsvar:::learn_dag_heur(Y, 2, F$k, E, restarts = nrs, ebic_gamma = V[[2]]) })[3]
  dd <- dag_compare(fit$parents, tp, F$k, 2)
  write.csv(data.frame(fam = j$fam, k = F$k, design = j$d, n = j$n, variant = j$v, restarts = nrs, secs = tm, cc_err = dd[["cc_FP"]] + dd[["cc_FN"]], cl_err = dd[["cl_FP"]] + dd[["cl_FN"]],
    cc_FP = dd[["cc_FP"]], cc_FN = dd[["cc_FN"]], cl_FP = dd[["cl_FP"]], cl_FN = dd[["cl_FN"]]), f_out, row.names = FALSE); NULL }
jobs <- do.call(rbind, lapply(names(fams), function(fn) expand.grid(fam = fn, d = fams[[fn]]$D, n = fams[[fn]]$ns, v = names(variants), stringsAsFactors = FALSE)))
jobs <- jobs[order(match(jobs$fam, names(fams)), match(jobs$v, names(variants)), jobs$d), ]
invisible(mclapply(split(jobs, seq_len(nrow(jobs))), function(j) one(as.list(j)), mc.cores = 2, mc.preschedule = FALSE))
