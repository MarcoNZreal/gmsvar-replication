# make_ext.R -- tables and figures for the extension: penalised screens, PC-type learner, k = 15.  Run from gm_R/ after run_ext.sh.
f3 <- function(x) sprintf("%.3f", x); f2d <- function(x) sprintf("%.2f", x); f1 <- function(x) sprintf("%.1f", x)
nfmt <- function(n) formatC(n, format = "d", big.mark = "{,}")
sc <- rbind(read.csv("results/screen_m1.csv"), read.csv("results/screen_m2.csv"), read.csv("results/screen_k15.csv"))
scr <- rbind(read.csv("results/screen_roc_m1.csv"), read.csv("results/screen_roc_m2.csv"), read.csv("results/screen_roc_k15.csv"))
cig <- rbind(read.csv("results/cig_main.csv"), read.csv("results/cig_m1b.csv"), read.csv("results/cig_k15.csv")); roc <- rbind(read.csv("results/cig_roc_main.csv"), read.csv("results/cig_roc_k15.csv"))
dx <- rbind(read.csv("results/dag_x1.csv"), read.csv("results/dag_x2.csv")); dk <- do.call(rbind, lapply(list.files("results", pattern = "^dag_k15_K15_n[0-9]+\\.csv$", full.names = TRUE), read.csv))
val <- function(df, mdl, n, mt, col) df[[col]][df$model == mdl & df$n == n & df$method == mt]
tval <- function(mdl, n, mt, col) cig[[col]][cig$model == mdl & cig$errors == "gaussian" & cig$n == n & cig$method == mt]
write_tab <- function(file, lines) writeLines(lines, file.path("paper/tables", file))

## Table: edge selection, penalised screens versus partial-correlation ranking
L <- c("\\begin{tabular}{llcccccc}", "\\toprule", "Model & $n$ & AUC $t$ & AUC glasso & AUC AGL & AUC NW & AUC ANW & ANW TPR/FPR \\\\", "\\midrule")
for (cl in list(c("M1", 200), c("M1", 500), c("R7", 500), c("R7", 2000), c("R7", 10000), c("K15", 1000), c("K15", 3000))) {
  n <- as.numeric(cl[2]); mdl <- cl[1]
  L <- c(L, sprintf("%s & %s & %s & %s & %s & %s & %s & %s / %s \\\\", sub("M", "", sub("K15", "15", mdl)), nfmt(n), f3(tval(mdl, n, "SIN", "auc")),
        f3(val(sc, mdl, n, "glasso", "auc")), f3(val(sc, mdl, n, "AGL", "auc")), f3(val(sc, mdl, n, "NW", "auc")), f3(val(sc, mdl, n, "ANW", "auc")),
        f3(val(sc, mdl, n, "ANW", "TPR")), f3(val(sc, mdl, n, "ANW", "FPR"))))
}
write_tab("tab_screens.tex", c(L, "\\bottomrule", "\\end{tabular}"))

## Table: DAG step, Models 1/1b (class recovery) and Model 2 (skeleton errors)
mths <- c("FULL", "GMTS-ua@0.05", "SIN", "GL-EBIC", "AGL", "ANW", "PC-ts@0.01", "PC-ts@0.05", "ORACLE")
hdr <- "Model & $n$ & no CIG & GMTS & SIN & glasso & AGL & ANW & PC .01 & PC .05 & oracle \\\\"
L <- c("\\begin{tabular}{llccccccccc}", "\\toprule", hdr, "\\midrule", "\\multicolumn{11}{l}{\\emph{Share of runs recovering the true DAG class}} \\\\")
for (mdl in c("M1", "M1b")) for (n in c(100, 200, 500, 2000))
  L <- c(L, sprintf("%s & %s & %s \\\\", sub("M", "", mdl), nfmt(n), paste(sapply(mths, function(mt) f2d(val(dx, mdl, n, mt, "equiv"))), collapse = " & ")))
L <- c(L, "\\midrule", "\\multicolumn{11}{l}{\\emph{Random designs R7: skeleton errors (missing plus extra edges)}} \\\\")
for (n in c(200, 500, 2000, 10000))
  L <- c(L, sprintf("R7 & %s & %s \\\\", nfmt(n), paste(sapply(mths, function(mt) f1(val(dx, "R7", n, mt, "SHD_skel"))), collapse = " & ")))
write_tab("tab_dag_x.tex", c(L, "\\bottomrule", "\\end{tabular}"))

## Table: k = 15 (edge selection and DAG)
L <- c("\\begin{tabular}{rlcccccc}", "\\toprule", "$n$ & Rule & TPR & FPR & FWER & skeleton errors & s per fit \\\\", "\\midrule")
sel <- c("GMTS-ua@0.05" = "GMTS-ua", "BIC" = "BIC", "SIN" = "SIN")
for (n in c(300, 1000, 3000, 10000)) {
  for (mt in c("FULL", "GMTS-ua@0.05", "BIC", "SIN", "GL-EBIC", "AGL", "NW", "ANW", "PC-ts@0.01", "PC-ts@0.05", "ORACLE")) {
    lab <- c(FULL = "no CIG", "GMTS-ua@0.05" = "GMTS $\\alpha{=}.05$", BIC = "BIC cutoff", SIN = "SIN", "GL-EBIC" = "glasso (EBIC)", AGL = "adaptive glasso", NW = "node-wise lasso",
             ANW = "adaptive node-wise", "PC-ts@0.01" = "PC-ts $.01$", "PC-ts@0.05" = "PC-ts $.05$", ORACLE = "oracle CIG")[mt]
    tp <- fp <- fw <- "--"
    smm <- c("GMTS-ua@0.05" = "GMTS-ua", BIC = "BIC", SIN = "SIN", AGL = "AGL", NW = "NW", ANW = "ANW", "GL-EBIC" = "glasso")[mt]
    if (!is.na(smm)) { src <- if (smm %in% c("GMTS-ua", "BIC", "SIN")) cig[cig$model == "K15" & cig$errors == "gaussian" & cig$n == n & cig$method == smm, ] else sc[sc$model == "K15" & sc$n == n & sc$method == smm, ]
      tp <- f3(src$TPR); fp <- f3(src$FPR); fw <- f2d(src$FWER) }
    L <- c(L, sprintf("%s & %s & %s & %s & %s & %s & %s \\\\", if (mt == "FULL") nfmt(n) else "", lab, tp, fp, fw, f1(val(dk, "K15", n, mt, "SHD_skel")), sprintf("%.1f", val(dk, "K15", n, mt, "sec_per_fit"))))
  }
  if (n != 10000) L <- c(L, "\\midrule")
}
write_tab("tab_k15.tex", c(L, "\\bottomrule", "\\end{tabular}"))

## Figures
COL <- c(t = "grey35", glasso = "#eb6834", AGL = "#2a78d6", NW = "#c98500", ANW = "#1baf7a")
pdf("paper/figures/fig_screen_roc.pdf", width = 8.2, height = 3.7)
par(mfrow = c(1, 2), mar = c(4.2, 4.4, 2.2, 0.8), mgp = c(2.6, .7, 0), las = 1, cex.axis = .85, cex.lab = .95, bty = "l")
for (cl in list(c("R7", 500), c("K15", 1000))) {
  n <- as.numeric(cl[2]); r <- roc[roc$model == cl[1] & roc$errors == "gaussian" & roc$n == n, ]; r <- r[order(r$FPR), ]
  plot(c(0, r$FPR, 1), c(0, r$TPR, 1), type = "l", lwd = 2, col = COL["t"], xlim = c(0, 1), ylim = c(0, 1), xlab = "False-positive rate", ylab = "True-positive rate",
       main = sprintf("%s, n = %s", if (cl[1] == "K15") "k = 15" else "R7", format(n, big.mark = ",")), font.main = 1, cex.main = .95)
  abline(0, 1, col = "grey85", lty = 3)
  for (v in c("glasso", "AGL", "NW", "ANW")) { q <- scr[scr$model == cl[1] & scr$n == n & scr$variant == v, ]; q <- q[order(q$FPR), ]
    lines(c(0, q$FPR, 1), c(0, q$TPR, 1), lwd = 2, col = COL[v], lty = c(glasso = 2, AGL = 1, NW = 3, ANW = 4)[v]) }
  if (cl[1] == "R7") legend("bottomright", c("partial-correlation ranking", "glasso", "adaptive glasso", "node-wise lasso", "adaptive node-wise"), bty = "n", cex = .75,
                            lwd = 2, lty = c(1, 2, 1, 3, 4), col = COL[c("t", "glasso", "AGL", "NW", "ANW")])
}
invisible(dev.off())

PC <- c(FULL = "#e87ba4", "GMTS-ua@0.05" = "#2a78d6", SIN = "#eb6834", "GL-EBIC" = "#8c6bb1", AGL = "#6250d6", ANW = "#1baf7a", "PC-ts@0.01" = "#c98500", ORACLE = "#52514e")
PL <- c(FULL = "no CIG (heuristic)", "GMTS-ua@0.05" = "GMTS .05", SIN = "SIN", "GL-EBIC" = "glasso", AGL = "adaptive glasso", ANW = "adaptive node-wise", "PC-ts@0.01" = "PC-ts .01", ORACLE = "oracle CIG")
pdf("paper/figures/fig_k15.pdf", width = 6.6, height = 4.4)
par(mar = c(4.2, 4.4, 1, 0.8), mgp = c(2.6, .7, 0), las = 1, cex.axis = .85, cex.lab = .95, bty = "l")
ns <- sort(unique(dk$n)); ymax <- max(dk$SHD_skel[dk$method %in% names(PC)])
plot(NA, xlim = range(ns), ylim = c(0, ymax), log = "x", xlab = "Sample size n", ylab = "Skeleton errors (missing + extra edges)")
grid(col = "grey92", lty = 1)
for (mt in names(PC)) { d <- dk[dk$method == mt, ]; d <- d[order(d$n), ]; lines(d$n, d$SHD_skel, col = PC[mt], lwd = 2, lty = if (mt == "ORACLE") 5 else 1); points(d$n, d$SHD_skel, col = PC[mt], pch = 16, cex = .9) }
legend("topright", PL[names(PC)], col = PC, lwd = 2, pch = 16, bty = "n", cex = .75)
invisible(dev.off())
cat("extension outputs written\n")
