# ebic_collect.R -- summarise results/ebic -> results/ebic_summary.csv
r <- do.call(rbind, lapply(list.files("results/ebic", full.names = TRUE), read.csv)); r$total <- r$cc_err + r$cl_err
r$variant <- factor(r$variant, c("BIC", "EBIC.5", "EBIC1", "ANW", "ANW+EBIC.5")); r$fam <- factor(r$fam, c("R7", "K20", "K25", "K30", "K50"))
a <- aggregate(cbind(total, cc_err, cl_err, cc_FN, cl_FN, secs) ~ variant + n + fam, r, mean); a$designs <- aggregate(total ~ variant + n + fam, r, length)$total
write.csv(a, "results/ebic_summary.csv", row.names = FALSE)
w <- reshape(a[, c("fam", "n", "variant", "total")], idvar = c("fam", "n"), timevar = "variant", direction = "wide"); names(w) <- sub("total.", "", names(w)); print(w, digits = 3, row.names = FALSE)
cat("\nwins against BIC (better/worse designs):\n")
for (f in levels(r$fam)) for (nn in sort(unique(r$n[r$fam == f]))) { s <- r[r$fam == f & r$n == nn, ]; b <- s[s$variant == "BIC", c("design", "total")]
  out <- sapply(c("EBIC.5", "EBIC1", "ANW", "ANW+EBIC.5"), function(v) { x <- merge(b, s[s$variant == v, c("design", "total")], by = "design"); sprintf("%d/%d", sum(x$total.y < x$total.x), sum(x$total.y > x$total.x)) })
  cat(f, nn, out, "\n") }
cat("\nmean secs:\n"); print(aggregate(secs ~ variant + fam, r[r$n == max(r$n[r$fam == "K30"]) | r$fam != "K30", ], mean), digits = 3)
