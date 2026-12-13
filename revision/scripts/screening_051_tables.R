# screening_051_tables.R -- LaTeX rows for the two tables of the screening paper, from results/screening051/*.csv. Run from revision/.
e <- read.csv("results/screening051/edges.csv"); s <- read.csv("results/screening051/search.csv")
f2 <- function(x) formatC(x, format = "f", digits = 2); f3 <- function(x) formatC(x, format = "f", digits = 3); f1 <- function(x) formatC(x, format = "f", digits = 1)
a <- aggregate(cbind(tpr, fpr, anyfalse, auc) ~ model + n + method, e, mean)
cat("% Table 1: TPR / FPR, AUC; then probability of at least one false edge\n")
for (mo in c("M1", "R7")) for (n in sort(unique(a$n[a$model == mo]))) { g <- function(me, v) a[a$model == mo & a$n == n & a$method == me, v]
  cat(sprintf("%s & %s & %s / %s & %s / %s & %s / %s & %s / %s & %s\\\\\n", if (mo == "M1") "1" else "R7", formatC(n, format = "d", big.mark = "\\,"),
    f2(g("GMTS-ua", "tpr")), f3(g("GMTS-ua", "fpr")), f2(g("BH", "tpr")), f3(g("BH", "fpr")), f2(g("BIC", "tpr")), f3(g("BIC", "fpr")), f2(g("SIN", "tpr")), f3(g("SIN", "fpr")), f2(g("GMTS-ua", "auc")))) }
for (n in sort(unique(a$n[a$model == "R7"]))) { g <- function(me) a[a$model == "R7" & a$n == n & a$method == me, "anyfalse"]
  cat(sprintf("R7 & %s & %s & %s & %s & %s & \\\\\n", formatC(n, format = "d", big.mark = "\\,"), f2(g("GMTS-ua")), f2(g("BH")), f2(g("BIC")), f2(g("SIN")))) }
s$col <- ifelse(s$gamma == 0.5, "ebic", s$screen); b <- aggregate(cbind(equiv, errors) ~ model + n + col, s, mean)
cat("% Table 2\n")
for (mo in c("M1", "R7")) for (n in sort(unique(b$n[b$model == mo]))) { v <- if (mo == "M1") "equiv" else "errors"; ff <- if (mo == "M1") f2 else f1
  g <- function(cn) ff(b[b$model == mo & b$n == n & b$col == cn, v])
  cat(sprintf("%s & %s & %s & %s & %s & %s & %s\\\\\n", formatC(n, format = "d", big.mark = "\\,"), g("none"), g("t5"), g("SIN"), g("ANW"), g("oracle"), g("ebic"))) }
