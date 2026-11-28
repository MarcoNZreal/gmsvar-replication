fs <- list.files("results/lagdens", "csv$", full.names = TRUE); d <- do.call(rbind, lapply(fs[!grepl("_designs", fs)], read.csv)); g <- do.call(rbind, lapply(fs[grepl("_designs", fs)], read.csv))
d$nd <- as.integer(substr(d$variant, 5, 6)); g$nd <- as.integer(substr(g$variant, 5, 6)); options(width = 220)
gg <- aggregate(cbind(cc_edges, lag_edges, compelled_window, compelled_contemp_only) ~ nd, g, sum); gg$lag_edges <- gg$lag_edges / 20; gg$root <- aggregate(root ~ nd, g, mean)$root; gg$share_compelled <- gg$compelled_window / gg$cc_edges; print(gg, digits = 3, row.names = FALSE)
d$err <- d$cc_FP + d$cc_FN + d$cl_FP + d$cl_FN; d$cc <- d$cc_FP + d$cc_FN
a <- aggregate(cbind(err, cc, cl_FP, cl_FN) ~ method + n + nd, d, mean, na.action = na.pass); s <- aggregate(cbind(comp, right, wrong, undec, miss, free, free_oriented) ~ method + n + nd, d, sum); a <- merge(a, s)
a$right_share <- a$right / a$comp; a$wrong_share <- a$wrong / a$comp; a$free_or <- ifelse(a$free > 0, a$free_oriented / a$free, NA)
# overall share of true contemporaneous edges whose reported status is wrong: compelled arrows wrong + free edges reported as compelled
a$misreported <- (a$wrong + a$free_oriented) / (a$comp + a$free)
a <- a[order(a$n, a$method, a$nd), ]; write.csv(a, "results/lag_density_summary.csv", row.names = FALSE); write.csv(d, "results/lag_density_all.csv", row.names = FALSE); write.csv(g, "results/lag_density_designs.csv", row.names = FALSE)
for (m in c("EBIC", "residual search, EBIC", "BIC")) { cat("\n==", m, "\n"); print(a[a$method == m, c("n", "nd", "err", "cc", "cl_FP", "cl_FN", "comp", "right_share", "wrong_share", "free", "free_or", "misreported")], digits = 2, row.names = FALSE) }
