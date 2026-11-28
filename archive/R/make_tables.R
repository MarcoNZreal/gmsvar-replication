# make_tables.R -- LaTeX tables for the paper, generated from results/*.csv (no hand-typed numbers).
dir.create("paper/tables", recursive = TRUE, showWarnings = FALSE)
cig <- rbind(read.csv("results/cig_main.csv"), read.csv("results/cig_m1b.csv"))
ng  <- read.csv("results/cig_nongauss.csv")
d1  <- read.csv("results/dag_m1.csv"); d2 <- read.csv("results/dag_m2.csv")
sw2 <- read.csv("results/dag_sweep2.csv"); f2 <- read.csv("results/dag_full2.csv")
f3 <- function(x) sprintf("%.3f", x); f2d <- function(x) sprintf("%.2f", x); f1 <- function(x) sprintf("%.1f", x)
nfmt <- function(n) formatC(n, format = "d", big.mark = "{,}")
write_tab <- function(file, lines) writeLines(lines, file.path("paper/tables", file))
g <- cig[cig$errors == "gaussian", ]
val <- function(df, mdl, n, mt, col) df[[col]][df$model == mdl & df$n == n & df$method == mt]

## Table 1: edge-selection performance
cells <- list(c("M1", 100), c("M1", 500), c("R7", 100), c("R7", 500), c("R7", 2000), c("R7", 50000))
ms <- c("GMTS-ua", "BH", "BIC", "SIN")
L <- c("\\begin{tabular}{llccccc}", "\\toprule",
       "Model & $n$ & GMTS $\\alpha{=}.05$ & BH & BIC cutoff & SIN & AUC \\\\",
       " & & TPR / FPR & TPR / FPR & TPR / FPR & TPR / FPR & \\\\", "\\midrule")
for (cl in cells) {
  n <- as.numeric(cl[2])
  cellv <- sapply(ms, function(mt) sprintf("%s / %s", f3(val(g, cl[1], n, mt, "TPR")), f3(val(g, cl[1], n, mt, "FPR"))))
  L <- c(L, sprintf("%s & %s & %s & %s \\\\", sub("M", "", cl[1]), nfmt(n), paste(cellv, collapse = " & "), f3(val(g, cl[1], n, "SIN", "auc"))))
}
write_tab("tab_cig.tex", c(L, "\\bottomrule", "\\end{tabular}"))

## Table 2: FWER at several n (shows non-vanishing FWER of fixed alpha rules)
L <- c("\\begin{tabular}{llccccc}", "\\toprule", "Model & $n$ & GMTS $\\alpha{=}.05$ & Bonferroni & SIN & BH & BIC cutoff \\\\", "\\midrule")
for (cl in list(c("M1", 500), c("M1", 5000), c("M1", 50000), c("R7", 500), c("R7", 5000), c("R7", 50000))) {
  n <- as.numeric(cl[2])
  L <- c(L, sprintf("%s & %s & %s \\\\", sub("M", "", cl[1]), nfmt(n),
                    paste(sapply(c("GMTS-ua", "GMTS-Bonf", "SIN", "BH", "BIC"), function(mt) f2d(val(g, cl[1], n, mt, "FWER"))), collapse = " & ")))
}
write_tab("tab_fwer.tex", c(L, "\\bottomrule", "\\end{tabular}"))

## Table 3: DAG recovery, Models 1 and 1b (exact class recovery)
L <- c("\\begin{tabular}{llcccccc}", "\\toprule", "Model & $n$ & no CIG & GMTS $\\alpha{=}.05$ & BH & BIC cutoff & SIN & oracle CIG \\\\", "\\midrule")
for (mdl in c("M1", "M1b")) for (n in c(100, 200, 500, 1000, 2000, 5000)) {
  L <- c(L, sprintf("%s & %s & %s \\\\", sub("M", "", mdl), nfmt(n),
                    paste(sapply(c("FULL", "GMTS-ua", "BH", "BIC", "SIN", "ORACLE"), function(mt) f2d(val(d1, mdl, n, mt, "equiv"))), collapse = " & ")))
}
write_tab("tab_dag_m1.tex", c(L, "\\bottomrule", "\\end{tabular}"))

## Table 4: Model 2 skeleton errors
L <- c("\\begin{tabular}{rcccccc}", "\\toprule", "$n$ & no CIG$^{\\ast}$ & GMTS $\\alpha{=}.05$ & GMTS $\\alpha{=}.5^{\\dagger}$ & BIC cutoff & SIN & oracle CIG \\\\", "\\midrule")
for (n in c(200, 500, 2000, 10000, 50000)) {
  fu <- f2$SHD_skel[f2$n == n & f2$method == "FULL"]; a5 <- sw2$SHD_skel[sw2$n == n & sw2$method == "GMTS-ua@0.5"]
  L <- c(L, sprintf("%s & %s & %s & %s & %s & %s & %s \\\\", nfmt(n), if (length(fu)) f1(fu) else "--", f1(val(d2, "R7", n, "GMTS-ua", "SHD_skel")),
                    if (length(a5)) f1(a5) else "--", f1(val(d2, "R7", n, "BIC", "SHD_skel")), f1(val(d2, "R7", n, "SIN", "SHD_skel")), f1(val(d2, "R7", n, "ORACLE", "SHD_skel"))))
}
write_tab("tab_dag_m2.tex", c(L, "\\bottomrule", "\\end{tabular}"))

## Table 5: Model 2 detail at n = 2000 and 10000 (FPR / TPR components), from the paired no-CIG run
L <- c("\\begin{tabular}{rlcccc}", "\\toprule", "$n$ & Method & Skeleton errors & contemp. FPR & lag$\\to$cur. TPR & lag$\\to$cur. FPR \\\\", "\\midrule")
for (n in c(500, 2000, 10000)) for (mt in c("FULL", "GMTS-ua@0.05", "ORACLE")) {
  r <- f2[f2$n == n & f2$method == mt, ]
  L <- c(L, sprintf("%s & %s & %s & %s & %s & %s \\\\", nfmt(n), c(FULL = "no CIG", "GMTS-ua@0.05" = "GMTS $\\alpha{=}.05$", ORACLE = "oracle CIG")[mt],
                    f1(r$SHD_skel), f3(r$cc_FPR), f3(r$cl_TPR), f3(r$cl_FPR)))
}
write_tab("tab_m2_detail.tex", c(L, "\\bottomrule", "\\end{tabular}"))

## Table 6: reproduction of the thesis tables (thesis convention: diagonal cells counted as true positives)
th <- c(`500` = .898, `2000` = .943, `5000` = .959)
L <- c("\\begin{tabular}{rcccc}", "\\toprule", "$n$ & Thesis Table 6.6 & $\\sigma_y^2=0.04$ (Sec.\\ 6.1) & $\\sigma_y^2=0.4$ (App.\\ A) \\\\", "\\midrule")
for (n in c(500, 2000, 5000)) L <- c(L, sprintf("%s & %s & %s & %s \\\\", nfmt(n), f3(th[[as.character(n)]]), f3(val(g, "M1", n, "GMTS-ua", "TPR_thesisconv")), f3(val(g, "M1b", n, "GMTS-ua", "TPR_thesisconv"))))
write_tab("tab_repro_m1.tex", sub("rcccc", "rccc", c(L, "\\bottomrule", "\\end{tabular}")))

th2 <- list(`GMTS-ua` = .774, `GMTS-Bonf` = .566, SIN = .577)
L <- c("\\begin{tabular}{lcc}", "\\toprule", "Method (Model 2, $n=500$) & Thesis Table 6.7 & Re-implementation$^{\\ast}$ \\\\", "\\midrule")
for (mt in names(th2)) L <- c(L, sprintf("%s & %s & %s \\\\", c("GMTS-ua" = "GMTS $\\alpha{=}.05$", "GMTS-Bonf" = "GMTS Bonferroni", SIN = "SIN")[mt], f3(th2[[mt]]), f3(val(g, "R7", 500, mt, "TPR_thesisconv"))))
write_tab("tab_repro_m2.tex", c(L, "\\bottomrule", "\\end{tabular}"))

## Non-Gaussian robustness
L <- c("\\begin{tabular}{llcccc}", "\\toprule", "Model & $n$ & GMTS $\\alpha{=}.05$ (Gauss.) & GMTS $\\alpha{=}.05$ ($t_5$) & SIN (Gauss.) & SIN ($t_5$) \\\\", " & & TPR / FPR & TPR / FPR & TPR / FPR & TPR / FPR \\\\", "\\midrule")
for (mdl in c("M1", "R7")) for (n in c(200, 500, 2000)) {
  cellv <- c(sapply(c("GMTS-ua"), function(mt) c(sprintf("%s / %s", f3(val(g, mdl, n, mt, "TPR")), f3(val(g, mdl, n, mt, "FPR"))), sprintf("%s / %s", f3(val(ng, mdl, n, mt, "TPR")), f3(val(ng, mdl, n, mt, "FPR"))))),
             sapply(c("SIN"), function(mt) c(sprintf("%s / %s", f3(val(g, mdl, n, mt, "TPR")), f3(val(g, mdl, n, mt, "FPR"))), sprintf("%s / %s", f3(val(ng, mdl, n, mt, "TPR")), f3(val(ng, mdl, n, mt, "FPR"))))))
  L <- c(L, sprintf("%s & %s & %s \\\\", sub("M", "", mdl), nfmt(n), paste(cellv, collapse = " & ")))
}
write_tab("tab_nongauss.tex", c(L, "\\bottomrule", "\\end{tabular}"))
cat("tables written\n")

## Appendix table: model matrices (generated from gm.R, so paper and code cannot disagree)
source("R/gm.R")
fmt_mat <- function(M) {
  rows <- apply(M, 1, function(r) paste(sapply(r, function(v) if (v == 0) "\\cdot" else sub("^-", "-", format(v, drop0trailing = TRUE))), collapse = " & "))
  paste0("\\begin{pmatrix}", paste(rows, collapse = " \\\\ "), "\\end{pmatrix}")
}
m1 <- model1(); m2 <- model2()
L <- c("Model~1 ($k=3$, $p=2$); $\\sigma_y^2=0.04$ (M1) or $0.4$ (M1b):", "\\[", paste0("A_0=", fmt_mat(m1$A0), ",\\quad A_1=", fmt_mat(m1$A[[1]]), ",\\quad A_2=", fmt_mat(m1$A[[2]]), "\\]"),
       sprintf("\\noindent with $D=\\diag(%s)$.\\medskip", paste(m1$sig2, collapse = ", ")),
       "", "Model~2 ($k=7$, $p=3$), zero entries shown as dots:", "{\\scriptsize\\setlength{\\arraycolsep}{2pt}\\begin{align*}",
       paste0("A_0&=", fmt_mat(m2$A0), "\\\\"), paste0("A_1&=", fmt_mat(m2$A[[1]]), "\\\\"),
       paste0("A_2&=", fmt_mat(m2$A[[2]]), "\\\\"), paste0("A_3&=", fmt_mat(m2$A[[3]])), "\\end{align*}}",
       sprintf("\\noindent with $D=\\diag(%s)$.", paste(m2$sig2, collapse = ", ")))
write_tab("tab_models.tex", L)
cat("models table written\n")

## Numbers quoted in the text -> paper/results_macros.tex
roc <- rbind(read.csv("results/cig_roc_main.csv"), read.csv("results/cig_roc_m1b.csv"))
gap <- 0; gapw <- ""
for (mdl in c("M1", "M1b", "R7")) for (n in unique(g$n[g$model == mdl])) {
  r <- roc[roc$model == mdl & roc$errors == "gaussian" & roc$n == n, ]; r <- r[order(r$FPR), ]
  if (nrow(r) < 3) next
  for (mt in c("SIN", "BH", "BIC", "GMTS-Bonf")) {
    pt <- g[g$model == mdl & g$n == n & g$method == mt, ]; if (!nrow(pt)) next
    if (pt$FPR < min(r$FPR) || pt$FPR > max(r$FPR)) next
    # average operating point vs average ROC: compare only where ROC is locally well defined
    ap <- approx(r$FPR, r$TPR, xout = pt$FPR, ties = mean)$y
    if (is.finite(ap) && abs(ap - pt$TPR) > gap) { gap <- abs(ap - pt$TPR); gapw <- sprintf("%s, n=%d, %s", mdl, n, mt) }
  }
}
fit <- rbind(d1, d2)
mac <- c(sprintf("\\newcommand{\\RocGap}{%.3f}", gap),
         sprintf("\\newcommand{\\FitSecScreened}{%.2f}", median(d2$sec_per_fit[d2$method %in% c("GMTS-ua", "BIC", "SIN", "BH")])),
         sprintf("\\newcommand{\\FitSecFull}{%.1f}", median(f2$sec_per_fit[f2$method == "FULL"])),
         sprintf("\\newcommand{\\FitSecOracle}{%.2f}", median(d2$sec_per_fit[d2$method == "ORACLE"])))
writeLines(mac, "paper/results_macros.tex"); cat("ROC gap:", gap, "at", gapw, "\n")
