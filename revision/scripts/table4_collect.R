a <- commandArgs(TRUE); rd <- function(d) do.call(rbind, lapply(list.files(d, full.names = TRUE), function(f) { x <- read.csv(f); x[, c("fam", "k", "design", "n", "variant", "secs", "cc_err", "cl_err")] }))
new <- rd(a[1]); new$tot <- new$cc_err + new$cl_err
old <- rd("../archive/results/ebic"); old$tot <- old$cc_err + old$cl_err; old <- old[old$variant %in% c("BIC", "EBIC.5", "ANW") & old$fam != "R7", ]
m <- merge(new, old, by = c("fam", "design", "n", "variant"), suffixes = c("", ".old"))
cat("fits compared:", nrow(m), " identical error counts:", sum(m$cc_err == m$cc_err.old & m$cl_err == m$cl_err.old), "\n"); d <- m$tot - m$tot.old; print(table(d))
w <- function(x, col) { r <- reshape(x[, c("fam", "n", "design", "variant", col)], idvar = c("fam", "n", "design"), timevar = "variant", direction = "wide"); names(r) <- sub(paste0(col, "."), "", names(r), fixed = TRUE); r }
s <- function(r) do.call(rbind, lapply(split(r, list(r$fam, r$n), drop = TRUE), function(z) { z <- z[complete.cases(z[, c("BIC", "EBIC.5")]), ]; dd <- z$EBIC.5 - z$BIC
  data.frame(fam = z$fam[1], n = z$n[1], designs = nrow(z), BIC = mean(z$BIC), EBIC = mean(z$EBIC.5), ANW = mean(z$ANW, na.rm = TRUE), diff = mean(dd), se = sd(dd) / sqrt(nrow(z)), anw_diff = mean(z$ANW - z$BIC, na.rm = TRUE), anw_se = sd(z$ANW - z$BIC, na.rm = TRUE) / sqrt(sum(!is.na(z$ANW)))) }))
cat("\nNEW\n"); print(s(w(new, "tot")), digits = 3, row.names = FALSE); cat("\nOLD (archive)\n"); print(s(w(old, "tot")), digits = 3, row.names = FALSE)
cat("\nmean secs (new)\n"); print(aggregate(secs ~ variant + fam + n, new, mean), digits = 3)
