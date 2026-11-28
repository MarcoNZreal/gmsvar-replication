# check_full_k15.R -- heuristic search (3 random restarts, as in the k = 15 study) against the full search
# (dynamic programme over all orderings) on K15 series; one penalty per call; prints each fit as it finishes.
source("R/dag_sim.R"); suppressPackageStartupMessages(library(gmsvar))
args <- commandArgs(TRUE); n <- as.numeric(args[1]); reps <- as.integer(args[2]); g <- as.numeric(args[3])
d <- design_set("K15")[[1]]; tp <- true_parent_sets(d)
err <- function(e) { v <- dag_compare(e$parents, tp, 15, 2); v[["cc_FP"]] + v[["cc_FN"]] + v[["cl_FP"]] + v[["cl_FN"]] }
f_out <- sprintf("results/full_k15_n%d_g%s.csv", n, g); if (file.exists(f_out)) file.remove(f_out)
for (r in seq_len(reps)) { set.seed(15000 + 97 * r + n); X <- simulate_svar(d, n)
  t1 <- system.time(f <- dag_exact(X, 2, ebic_gamma = g))[3]
  t2 <- system.time(h <- dag_heuristic(X, 2, restarts = 3, ebic_gamma = g))[3]
  row <- data.frame(n = n, r = r, gamma = g, same = identical(lapply(f$parents, sort), lapply(h$parents, sort)),
    dscore = h$score - f$score, err_full = err(f), err_heur = err(h), t_full = t1, t_heur = t2)
  write.table(row, f_out, sep = ",", append = file.exists(f_out), col.names = !file.exists(f_out), row.names = FALSE)
  print(row); flush.console() }
