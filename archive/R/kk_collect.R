# kk_collect.R -- usage: Rscript R/kk_collect.R k ; aggregates results/k<k>v/*.csv -> results/k<k>_summary.csv
k <- as.integer(commandArgs(TRUE)[1]); fs <- list.files(sprintf("results/k%dv", k), "csv$", full.names = TRUE); res <- do.call(rbind, lapply(fs, read.csv)); res <- res[!duplicated(res[, c("design", "n", "variant")]), ]; res$total <- res$cc_err + res$cl_err
res$variant <- factor(res$variant, c("none", "GMTS .05", "GMTS .3", "BIC", "SIN", "AGL", "ANW"))
agg <- aggregate(cbind(total, cc_err, cl_err, cc_FN, cl_FN, secs, cig_edges) ~ n + variant, res, mean, na.action = na.pass)
agg$designs <- as.vector(table(res$n, res$variant)[cbind(match(agg$n, sort(unique(res$n))), as.integer(agg$variant))])
agg <- agg[order(agg$n, agg$variant), ]; write.csv(agg, sprintf("results/k%d_summary.csv", k), row.names = FALSE)
cat("true links per design: contemporaneous", mean(res$true_cc), "lagged", mean(res$true_cl), "(scored cells:", k*((k-1)/2+k*2), ")\n"); print(agg, digits = 3, row.names = FALSE)
# paired differences against the unscreened search
w <- reshape(res[, c("design", "n", "variant", "total")], idvar = c("design", "n"), timevar = "variant", direction = "wide")
for (nn in sort(unique(res$n))) { s <- w[w$n == nn, ]; cat("\nn =", nn, "(", nrow(s), "designs ): mean (screened - unscreened) total errors, and number of designs where the screen is better/worse\n")
  for (v in setdiff(levels(res$variant), "none")) { d <- s[[paste0("total.", v)]] - s[["total.none"]]; cat(sprintf("  %-9s %+6.1f  better %d worse %d\n", v, mean(d, na.rm = TRUE), sum(d < 0, na.rm = TRUE), sum(d > 0, na.rm = TRUE))) } }
