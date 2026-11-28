# make_tab_ebic.R -- LaTeX table of the BIC / extended BIC / ANW comparison (results/ebic) -> paper/tables/tab_ebic.tex
r <- do.call(rbind, lapply(list.files("results/ebic", full.names = TRUE), read.csv)); r$t <- r$cc_err + r$cl_err
r <- r[r$variant != "ANW+EBIC.5", ]
w <- reshape(r[, c("fam", "design", "n", "variant", "t")], idvar = c("fam", "design", "n"), timevar = "variant", direction = "wide")
fams <- c(R7 = "7 (R7)", K20 = "20", K25 = "25", K30 = "30", K50 = "50")
lines <- c("\\begin{tabular}{rrrccccc}", "\\toprule", "$k$ & $n$ & designs & BIC & EBIC, $\\gamma=0.5$ & EBIC, $\\gamma=1$ & ANW screen & EBIC$_{0.5}-$BIC \\\\", "\\midrule")
for (f in names(fams)) { s <- w[w$fam == f, ]; for (nn in sort(unique(s$n))) { x <- s[s$n == nn, ]; d <- x$t.EBIC.5 - x$t.BIC
  lines <- c(lines, sprintf("%s & %s & %d & %.1f & %.1f & %.1f & %.1f & $%+.1f$ (%.1f) \\\\", if (nn == min(s$n)) fams[[f]] else "", format(nn, big.mark = "{,}"), nrow(x),
    mean(x$t.BIC), mean(x$t.EBIC.5), mean(x$t.EBIC1), mean(x$t.ANW), mean(d), sd(d) / sqrt(length(d)))) }
  if (f != "K50") lines <- c(lines, "\\addlinespace") }
writeLines(c(lines, "\\bottomrule", "\\end{tabular}"), "paper/tables/tab_ebic.tex")
