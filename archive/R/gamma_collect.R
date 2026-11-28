# gamma_collect.R -- summary of the gamma sensitivity analysis -> results/gamma_summary.csv and paper/tables/tab_gamma.tex
sm <- do.call(rbind, lapply(list.files("results", "^gamma_(M1|R7|K15)_n[0-9]+\\.csv$", full.names = TRUE), read.csv))
a1 <- aggregate(cbind(equiv, skel) ~ gamma + n + model, sm, mean)
lg <- do.call(rbind, lapply(list.files("results/ebic", full.names = TRUE), read.csv)); lg <- lg[lg$fam != "R7" & lg$variant %in% c("BIC", "EBIC.25", "EBIC.5", "EBIC.75", "EBIC1"), ]
lg$gamma <- c(BIC = 0, EBIC.25 = 0.25, EBIC.5 = 0.5, EBIC.75 = 0.75, EBIC1 = 1)[lg$variant]; lg$skel <- lg$cc_err + lg$cl_err
a2 <- aggregate(skel ~ gamma + n + fam, lg, mean); names(a2)[3] <- "model"
G <- c(0, 0.25, 0.5, 0.75, 1); rows <- NULL
add <- function(model, n, what, a) { v <- sapply(G, function(g) a[[what]][a$model == model & a$n == n & a$gamma == g]); data.frame(model = model, n = n, what = what, t(v)) }
for (n in c(100, 500, 2000)) rows <- rbind(rows, add("M1", n, "equiv", a1))
for (n in c(200, 500, 2000, 10000)) rows <- rbind(rows, add("R7", n, "skel", a1))
for (n in c(300, 1000, 3000, 10000)) rows <- rbind(rows, add("K15", n, "skel", a1))
for (f in c("K20", "K25", "K30")) for (n in c(300, 1000, 3000)) rows <- rbind(rows, add(f, n, "skel", a2))
rows <- rbind(rows, add("K50", 1000, "skel", a2)); names(rows)[4:8] <- paste0("g", G)
write.csv(rows, "results/gamma_summary.csv", row.names = FALSE); print(rows, digits = 3)
lab <- c(M1 = "Model 1", R7 = "R7", K15 = "$k=15$", K20 = "$k=20$", K25 = "$k=25$", K30 = "$k=30$", K50 = "$k=50$")
L <- c("\\begin{tabular}{llrccccc}", "\\toprule", "Design & measure & $n$ & $\\gamma=0$ (BIC) & $0.25$ & $0.5$ & $0.75$ & $1$ \\\\", "\\midrule"); prev <- ""
for (i in seq_len(nrow(rows))) { r <- rows[i, ]; v <- unlist(r[4:8]); fmt <- if (r$what == "equiv") "%.2f" else "%.1f"
  best <- if (r$what == "equiv") which(v == max(v)) else which(v == min(v)); s <- sprintf(fmt, v); s[best] <- paste0("\\textbf{", s[best], "}")
  if (r$model != prev && prev != "") L <- c(L, "\\addlinespace")
  L <- c(L, sprintf("%s & %s & %s & %s \\\\", if (r$model != prev) lab[[r$model]] else "", if (r$model != prev) (if (r$what == "equiv") "class" else "errors") else "", format(r$n, big.mark = "{,}"), paste(s, collapse = " & "))); prev <- r$model }
writeLines(c(L, "\\bottomrule", "\\end{tabular}"), "paper/tables/tab_gamma.tex")
