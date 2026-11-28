# collect check_best_subset.R results
fs <- Sys.glob("results/bs_*.rds"); L <- lapply(fs, readRDS)
out <- do.call(rbind, lapply(L, `[[`, "out")); nodes <- do.call(rbind, lapply(L, `[[`, "nodes"))
out$model <- factor(out$model, c("M1", "R7"))
a <- aggregate(cbind(same, worse = dscore > 1e-6, dscore, err_ge, err_bs, cls_ge, cls_bs) ~ gamma + model + n, out, mean)
a$reps <- aggregate(r ~ gamma + model + n, out, length)$r
nd <- aggregate(cbind(nodes, node_same) ~ gamma + model + n, nodes, sum); a$node_same <- nd$node_same / nd$nodes
a$dscore_max <- aggregate(dscore ~ gamma + model + n, out, max)$dscore
write.csv(a, "results/check_best_subset_summary.csv", row.names = FALSE)
print(a[order(a$gamma, a$model, a$n), ], digits = 3, row.names = FALSE)
