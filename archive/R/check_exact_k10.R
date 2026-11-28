# Exact vs heuristic search (defaults: extended BIC gamma = 0.5, 3 random restarts) for k = 8, 9, 10,
# to justify search = "auto" using the exact programme up to k = 10 in gmsvar 0.4.0.
library(gmsvar)
res <- list()
for (k in 8:10) for (d in 1:10) {
  des <- random_svar(k = k, p = 2, seed = 1000 * k + d)
  for (n in c(300, 1000)) {
    set.seed(100 * d + n); X <- simulate_svar(des, n)
    t1 <- system.time(ex <- dag_exact(X, 2, ebic_gamma = 0.5))[3]
    t2 <- system.time(he <- dag_heuristic(X, 2, restarts = 3, ebic_gamma = 0.5))[3]
    same <- all(mapply(function(a, b) setequal(a, b), ex$parents, he$parents))
    res[[length(res) + 1]] <- data.frame(k = k, design = d, n = n, same = same,
      dscore = if (!is.null(he$score)) he$score - ex$score else NA, t_exact = t1, t_heur = t2)
  }
}
res <- do.call(rbind, res); rownames(res) <- NULL
write.csv(res, "results/check_exact_k10.csv", row.names = FALSE)
print(aggregate(cbind(same, dscore, t_exact, t_heur) ~ k + n, res, mean))
print(res[!res$same, ])
