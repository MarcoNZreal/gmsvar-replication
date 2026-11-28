# k100_sim.R -- k = 100 random SVAR(2) designs (m = 300): unscreened extended-BIC search against screened searches, at N well above, near and below m.
# Restartable: one file per (design, n, method) in results/k100/. Heuristic search, greedy start + local search, no restarts; extended BIC (gamma = 0.5) throughout.
suppressPackageStartupMessages({library(gmsvar); library(parallel)})
dir.create("results/k100", showWarnings = FALSE)
k <- 100; p <- 2
one <- function(j) {
  f_out <- sprintf("results/k100/%d_%d_%s.csv", j$d, j$n, j$v); if (file.exists(f_out)) return(NULL)
  m <- random_svar(k, p, seed = 100000 + j$d); tp <- true_parent_sets(m); set.seed(101000 + 10 * j$d + j$n %% 997); Y <- scale(simulate_svar(m, j$n), scale = FALSE)
  t_scr <- system.time(E <- switch(j$v, none = NULL, ANW = cig_screen(Y, p, "ANW"), NW = cig_screen(Y, p, "NW"),
                                   GMTS05 = cig_estimate(Y, p, "GMTS-ua", 0.05), GMTS30 = cig_estimate(Y, p, "GMTS-ua", 0.3)))[3]
  t_srch <- system.time(fit <- tryCatch(gmsvar:::learn_dag_heur(Y, p, k, E, restarts = 0, ebic_gamma = 0.5), error = function(e) NULL))[3]
  row <- data.frame(design = j$d, n = j$n, method = j$v, secs_screen = t_scr, secs_search = t_srch, ok = !is.null(fit), cc_err = NA, cl_err = NA, cc_FN = NA, cl_FN = NA,
                    cig_edges = if (is.null(E)) NA else sum(E[upper.tri(E)]))
  if (!is.null(fit)) { dd <- dag_compare(fit$parents, tp, k, p); row$cc_err <- dd[["cc_FP"]] + dd[["cc_FN"]]; row$cl_err <- dd[["cl_FP"]] + dd[["cl_FN"]]; row$cc_FN <- dd[["cc_FN"]]; row$cl_FN <- dd[["cl_FN"]] }
  write.csv(row, f_out, row.names = FALSE); NULL }
jobs <- list()
for (jj in list(list(1, 1000, "none"), list(1, 400, "none"), list(2, 1000, "none"))) jobs[[length(jobs) + 1]] <- list(d = jj[[1]], n = jj[[2]], v = jj[[3]])   # slow ones first
for (d in 1:3) for (n in c(1000, 400, 250)) for (v in c("ANW", "NW", "GMTS05", "GMTS30")) if (!(n < 300 && grepl("GMTS", v))) jobs[[length(jobs) + 1]] <- list(d = d, n = n, v = v)
invisible(mclapply(jobs, one, mc.cores = 2, mc.preschedule = FALSE))
