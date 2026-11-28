fs <- list.files("results/lagdes", "csv$", full.names = TRUE); d <- do.call(rbind, lapply(fs[!grepl("_designs", fs)], read.csv)); g <- do.call(rbind, lapply(fs[grepl("_designs", fs)], read.csv))
ord <- c("baseline", "own_lags", "strong_ar", "unequal_var", "weak_dynamics", "dense_lag1", "no_lags"); options(width = 220)
cat("designs (sums over the 20 designs unless stated)\n"); gg <- do.call(rbind, lapply(ord, function(v) { x <- g[g$variant == v, ]; data.frame(variant = v, cc_edges = sum(x$cc_edges), lag_edges_mean = mean(x$lag_edges), compelled_window = sum(x$compelled_window), compelled_contemp_only = sum(x$compelled_contemp_only), root = round(mean(x$root), 2), diag1 = round(mean(x$diag1), 2), var_ratio = round(median(x$var_ratio), 1)) })); print(gg, row.names = FALSE)
d$err <- d$cc_FP + d$cc_FN + d$cl_FP + d$cl_FN; d$cc <- d$cc_FP + d$cc_FN; d$cl <- d$cl_FP + d$cl_FN
a <- aggregate(cbind(err, cc, cl, cl_FP, cl_FN) ~ method + n + variant, d, mean, na.action = na.pass)
s <- aggregate(cbind(comp, right, wrong, undec, miss, free, free_oriented) ~ method + n + variant, d, sum); a <- merge(a, s)
a$right_share <- a$right / a$comp; a$wrong_share <- a$wrong / a$comp; a$undec_share <- a$undec / a$comp; a$free_or_share <- ifelse(a$free > 0, a$free_oriented / a$free, NA)
a$variant <- factor(a$variant, ord); a <- a[order(a$n, a$variant, a$method), ]
write.csv(a, "results/lag_designs_summary.csv", row.names = FALSE); write.csv(d, "results/lag_designs_all.csv", row.names = FALSE); write.csv(g, "results/lag_designs_designs.csv", row.names = FALSE)
print(a[, c("n", "variant", "method", "err", "cc", "cl", "cl_FP", "cl_FN", "right_share", "wrong_share", "undec_share", "free_or_share")], digits = 2, row.names = FALSE)
# s.e. of mean errors (across 100 series) for reference

