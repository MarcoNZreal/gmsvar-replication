# heuristic (3 restarts) vs exact search on the random designs: 40 runs per sample size, design = run mod 20
source("R/gm.R"); source("R/dag.R"); source("R/dag_heur.R"); ds <- design_set("R7"); k <- 7; p <- 3; out <- NULL
for (n in c(200, 500, 2000)) { set.seed(5100 + n)
  for (r in 1:40) { m <- ds[[design_idx(ds, r)]]; X <- simulate_svar(m, n); e <- learn_dag(X, p, k); h <- learn_dag_heur(X, p, k)
    out <- rbind(out, data.frame(n = n, run = r, same = identical(e$parents, h$parents), gap = h$score - e$score)) } }
write.csv(out, "results/heur_vs_exact_R7.csv", row.names = FALSE)
for (n in unique(out$n)) { o <- out[out$n == n, ]; cat(sprintf("R7 n=%d: same parents %d/%d, BIC gap > 1e-6 in %d runs (max gap %.2f BIC units)\n", n, sum(o$same), nrow(o), sum(o$gap > 1e-6), max(o$gap))) }
