# make_glasso.R -- tables, figure and macros for the graphical-lasso comparison.  Run from gm_R/ after glasso_sim.R and dag_sim.R gl1/gl2.
f3 <- function(x) sprintf("%.3f", x); f2d <- function(x) sprintf("%.2f", x); f1 <- function(x) sprintf("%.1f", x)
nfmt <- function(n) formatC(n, format = "d", big.mark = "{,}")
gl  <- read.csv("results/glasso_main.csv"); glr <- read.csv("results/glasso_roc_main.csv")
cig <- rbind(read.csv("results/cig_main.csv"), read.csv("results/cig_m1b.csv")); roc <- read.csv("results/cig_roc_main.csv")
g1 <- read.csv("results/dag_gl1.csv"); g2 <- read.csv("results/dag_gl2.csv")
val <- function(df, mdl, n, mt, col) df[[col]][df$model == mdl & df$n == n & df$method == mt]
tval <- function(mdl, n, mt, col) cig[[col]][cig$model == mdl & cig$errors == "gaussian" & cig$n == n & cig$method == mt]
tpr_at <- function(mdl, n, fpr) { r <- roc[roc$model == mdl & roc$errors == "gaussian" & roc$n == n, ]; r <- r[order(r$FPR), ]; approx(r$FPR, r$TPR, xout = fpr, ties = mean, rule = 2)$y }

## Table: edge selection, glasso versus partial-correlation ranking
L <- c("\\begin{tabular}{llccccc}", "\\toprule", "Model & $n$ & AUC $t$ & AUC gl. & AUC gl.-S & EBIC TPR/FPR & $t$ TPR, same FPR \\\\", "\\midrule")
for (cl in list(c("M1", 200), c("M1", 500), c("M1", 2000), c("R7", 200), c("R7", 500), c("R7", 2000), c("R7", 10000))) {
  n <- as.numeric(cl[2]); mdl <- cl[1]
  e <- gl[gl$model == mdl & gl$n == n & gl$method == "glasso-EBIC", ]
  L <- c(L, sprintf("%s & %s & %s & %s & %s & %s / %s & %s \\\\", sub("M", "", mdl), nfmt(n), f3(tval(mdl, n, "SIN", "auc")),
                    f3(val(gl, mdl, n, "glasso-EBIC", "auc")), f3(val(gl, mdl, n, "glasso-S-EBIC", "auc")), f3(e$TPR), f3(e$FPR), f3(tpr_at(mdl, n, e$FPR))))
}
writeLines(c(L, "\\bottomrule", "\\end{tabular}"), "paper/tables/tab_glasso.tex")

## Table: DAG step with glasso screens
mths <- c("FULL", "GMTS-ua@0.05", "GL-BIC", "GL-EBIC", "GLS-EBIC", "ORACLE")
L <- c("\\begin{tabular}{llcccccc}", "\\toprule", "Model & $n$ & no CIG & GMTS $\\alpha{=}.05$ & glasso-BIC & glasso-EBIC & glasso-S-EBIC & oracle CIG \\\\", "\\midrule",
       "\\multicolumn{8}{l}{\\emph{Share of runs recovering the true DAG class}} \\\\")
for (mdl in c("M1", "M1b")) for (n in c(100, 200, 500, 2000))
  L <- c(L, sprintf("%s & %s & %s \\\\", sub("M", "", mdl), nfmt(n), paste(sapply(mths, function(mt) f2d(val(g1, mdl, n, mt, "equiv"))), collapse = " & ")))
L <- c(L, "\\midrule", "\\multicolumn{8}{l}{\\emph{Random designs R7: skeleton errors (missing plus extra edges)}} \\\\")
for (n in c(200, 500, 2000, 10000))
  L <- c(L, sprintf("R7 & %s & %s \\\\", nfmt(n), paste(sapply(mths, function(mt) f1(val(g2, "R7", n, mt, "SHD_skel"))), collapse = " & ")))
writeLines(c(L, "\\bottomrule", "\\end{tabular}"), "paper/tables/tab_dag_gl.tex")

## Figure: ROC of glasso path vs t-test ranking
COL <- c(t = "grey35", U = "#eb6834", S = "#6250d6")
pdf("paper/figures/fig_glasso.pdf", width = 8.2, height = 3.7)
par(mfrow = c(1, 2), mar = c(4.2, 4.4, 2.2, 0.8), mgp = c(2.6, .7, 0), las = 1, cex.axis = .85, cex.lab = .95, bty = "l")
for (cl in list(c("M1", 500), c("R7", 500))) {
  n <- as.numeric(cl[2]); r <- roc[roc$model == cl[1] & roc$errors == "gaussian" & roc$n == n, ]; r <- r[order(r$FPR), ]
  plot(c(0, r$FPR, 1), c(0, r$TPR, 1), type = "l", lwd = 2, col = COL["t"], xlim = c(0, 1), ylim = c(0, 1), xlab = "False-positive rate", ylab = "True-positive rate",
       main = sprintf("Model %s, n = %d", sub("M", "", cl[1]), n), font.main = 1, cex.main = .95)
  abline(0, 1, col = "grey85", lty = 3)
  for (v in c("glasso", "glasso-S")) {
    q <- glr[glr$model == cl[1] & glr$n == n & glr$variant == v, ]; q <- q[order(q$FPR), ]
    lines(c(0, q$FPR, 1), c(0, q$TPR, 1), lwd = 2, col = if (v == "glasso") COL["U"] else COL["S"], lty = if (v == "glasso") 2 else 4)
    e <- gl[gl$model == cl[1] & gl$n == n & gl$method == paste0(v, "-EBIC"), ]
    points(e$FPR, e$TPR, pch = if (v == "glasso") 16 else 17, col = if (v == "glasso") COL["U"] else COL["S"], cex = 1.3)
  }
  if (cl[1] == "M1") legend("bottomright", c("partial-correlation ranking", "glasso path", "glasso, lag-lag block unpenalised", "EBIC choice (points)"), bty = "n", cex = .75,
                            lwd = c(2, 2, 2, NA), lty = c(1, 2, 4, NA), pch = c(NA, NA, NA, 16), col = c(COL["t"], COL["U"], COL["S"], "grey30"))
}
invisible(dev.off())

## Macros
a <- function(mdl, n) val(gl, mdl, n, "glasso-EBIC", "auc")
mac <- c(sprintf("\\newcommand{\\GlAucMoneFiveHundred}{%.2f}", a("M1", 500)), sprintf("\\newcommand{\\GlAucMtwoFiveHundred}{%.2f}", a("R7", 500)),
         sprintf("\\newcommand{\\GlSecM}{%.1f}", median(gl$sec_per_path[gl$model == "R7" & gl$method == "glasso-EBIC"])))
writeLines(mac, "paper/results_macros_gl.tex"); cat("glasso outputs written\n")
