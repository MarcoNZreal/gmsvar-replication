# ebic_small.R -- BIC vs extended BIC with the exact search in Model 1 (200 replications) and R7 (100 replications cycling the 20 designs).
suppressPackageStartupMessages({library(gmsvar); library(parallel)})
cells <- rbind(expand.grid(fam = "M1", n = c(100, 200, 500, 2000), stringsAsFactors = FALSE), expand.grid(fam = "R7", n = c(200, 500, 2000), stringsAsFactors = FALSE))
run <- function(fam, n, r) {
  if (fam == "M1") { m <- gmsvar:::model1(); k <- 3; p <- 2 } else { d <- ((r - 1) %% 20) + 1; m <- random_svar(7, 3, seed = 7000 + d, parents = 1.5, off1 = 12, off2 = 9); k <- 7; p <- 3 }
  tp <- true_parent_sets(m); set.seed(88000 + 1000 * (fam == "R7") + 10 * r + match(n, c(100, 200, 500, 2000))); Y <- simulate_svar(m, n)
  do.call(rbind, lapply(c(0, 0.5, 1), function(g) { f <- gmsvar:::learn_dag(Y, p, k, NULL, ebic_gamma = g); d <- dag_compare(f$parents, tp, k, p)
    data.frame(fam = fam, n = n, r = r, gamma = g, equiv = d[["equiv"]], skel = d[["cc_FP"]] + d[["cc_FN"]] + d[["cl_FP"]] + d[["cl_FN"]]) })) }
res <- do.call(rbind, lapply(seq_len(nrow(cells)), function(c) { R <- if (cells$fam[c] == "M1") 200 else 100
  do.call(rbind, mclapply(seq_len(R), function(r) run(cells$fam[c], cells$n[c], r), mc.cores = 2)) }))
write.csv(res, "results/ebic_small.csv", row.names = FALSE)
print(aggregate(cbind(equiv, skel) ~ gamma + n + fam, res, mean), digits = 3)
