# lag_precision_summary.R -- the "reported arrows correct" column of Table 6 (Paper 1) from the output of lag_precision.R.
d <- do.call(rbind, lapply(list.files("results/lagprec", "^dens.*csv$", full.names = TRUE), read.csv)); d$nd <- as.integer(substr(d$variant, 5, 6))
a <- aggregate(cbind(reported, correct, reversed) ~ nd + n, d, sum); a$correct_pct <- round(100 * a$correct / a$reported)
write.csv(d, "results/lag_precision_all.csv", row.names = FALSE); print(a[order(a$n, a$nd), ])
