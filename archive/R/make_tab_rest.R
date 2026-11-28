# make_tab_rest.R -- tab_ext.tex (Table 2), tab_k30.tex (Table S4) and tab_k100.tex (Table 4) from the saved results.
# Inputs: results/ext_ours_ebic.csv, results/pcts_tig.log (R/run_pcts_tig.R), results/tig_M1.log, results/tigramite_R7.log,
# results/tig_K15.log (R/run_tigramite.py), results/tpc.log, results/tpc_R7.log, results/tpc_M1.log (R/run_tpc.R), results/pcalg_all.log,
# results/pcalg_R7.log, results/pcalg_M2_K15.log (R/run_pcalg.R), results/bnlearn.log, results/bnlearn_R7.log (R/run_bnlearn.R),
# results/k30_summary.csv (R/k30_collect.R), results/k100_all.csv (R/k100_sim.R).  Run from gm_R/.
r1 <- function(x) sprintf("%.1f", floor(x * 10 + 0.5 + 1e-9) / 10)   # round half up, as in the paper
grab <- function(file, pattern, field) {                              # numeric value of `field` on the first line matching `pattern`
  L <- grep(pattern, readLines(file), value = TRUE)[1]; stopifnot(!is.na(L))
  as.numeric(sub(paste0(".*", field, "[^0-9]*([0-9.]+).*"), "\\1", L))
}

## Table 2: published learners
eo <- read.csv("results/ext_ours_ebic.csv"); ours <- function(mdl, n, col) eo[eo$model == mdl & eo$n == n, col]
cells <- list(c("M1", 500), c("R7", 500), c("R7", 2000), c("K15", 1000))
row <- function(lab, f) sprintf("%s & %s \\\\", lab, paste(sapply(cells, function(c) r1(f(c[1], as.numeric(c[2])))), collapse = " & "))
tig <- function(m, n) switch(m, M1 = grab("results/tig_M1.log", sprintf("^M1 n=%d alpha=0.01", n), "skel_err="),
  R7 = grab("results/tigramite_R7.log", sprintf("'n': %d, 'alpha': 0.01", n), "skel_err': np.float64\\("),
  K15 = grab("results/tig_K15.log", "'alpha': 0.01", "skel_err': np.float64\\("))
tpc <- function(m, n) grab(switch(m, R7 = "results/tpc_R7.log", M1 = "results/tpc_M1.log", "results/tpc.log"), sprintf("%s n=%d alpha=0.01", m, n), "tpc=")
pcalg <- function(m, n, what) grab(switch(m, R7 = "results/pcalg_R7.log", K15 = "results/pcalg_M2_K15.log", "results/pcalg_all.log"), sprintf("%s n=%d", m, n), paste0(what, "="))
bn <- function(m, n, alg) grab(if (m == "R7") "results/bnlearn_R7.log" else "results/bnlearn.log", sprintf("%s n=%d %s ", m, n, alg), "skel_err=")
L <- c("\\begin{tabular}{lcccc}", "\\toprule", " & M1 & R7 & R7 & $k=15$ \\\\", " & $n=500$ & $n=500$ & $n=2000$ & $n=1000$ \\\\", "\\midrule",
  row("Our search, BIC, no screen", function(m, n) ours(m, n, "bic")),
  row("Our search, extended BIC (\\texttt{gmsvar} default)", function(m, n) ours(m, n, "ebic")),
  row("PC-ts, $\\alpha=0.01$ (ours)", function(m, n) grab("results/pcts_tig.log", sprintf("^%s n=%d ", m, n), "skel_err=")),
  row("PCMCI$^{+}$ (\\texttt{tigramite}), $\\alpha=0.01$", tig),
  row("tiered PC (\\texttt{tpc}), $\\alpha=0.01$", tpc),
  row("PC (\\texttt{pcalg}), $\\alpha=1/\\sqrt n$", function(m, n) pcalg(m, n, "PC")),
  row("GES, BIC (\\texttt{pcalg}; \\texttt{causal-learn} on M1)", function(m, n) pcalg(m, n, "GES")),
  row("hill climbing, BIC (\\texttt{bnlearn})", function(m, n) bn(m, n, "hc")),
  row("tabu search, BIC (\\texttt{bnlearn})", function(m, n) bn(m, n, "tabu")),
  "\\bottomrule", "\\end{tabular}")
writeLines(L, "paper/tables/tab_ext.tex")

## Table S4: screens at k = 30
s <- read.csv("results/k30_summary.csv"); vv <- c("none", "GMTS .05", "GMTS .3", "BIC", "SIN", "AGL", "ANW")
g <- function(n, v, col) s[s$n == n & s$variant == v, col]
L <- c("\\begin{tabular}{lccccccc}", "\\toprule", " & no CIG & GMTS .05 & GMTS .3 & BIC cutoff & SIN & AGL & ANW \\\\", "\\midrule",
  "\\multicolumn{8}{l}{\\emph{Mean skeleton errors (contemporaneous plus lagged), 6 designs}} \\\\")
for (n in c(300, 1000, 3000)) L <- c(L, sprintf("$n=%s$ & %s \\\\", if (n >= 1000) sub("000$", "{,}000", n) else n, paste(sapply(vv, function(v) r1(g(n, v, "total"))), collapse = " & ")))
L <- c(L, "\\midrule\\multicolumn{8}{l}{\\emph{Mean time of one fit (s), $n=1000$}} \\\\", sprintf("& %s \\\\", paste(sapply(vv, function(v) sprintf("%.0f", g(1000, v, "secs"))), collapse = " & ")),
  "\\bottomrule\\end{tabular}")
writeLines(L, "paper/tables/tab_k30.tex")

## Table 4: k = 100
d <- read.csv("results/k100_all.csv"); d$err <- d$cc_err + d$cl_err
cell <- function(n, mt, dig = 1) { x <- d[d$n == n & d$method == mt, ]; mins <- mean(x$secs) / 60
  sprintf("%s (%s min)", if (dig == 0) sprintf("%.0f", mean(x$err)) else sprintf("%.1f", mean(x$err)), if (mins < 2) sprintf("%.0f", mins) else if (abs(mins - 2.5) < 0.25) "2.5" else sprintf("%.0f", mins)) }
L <- c("\\begin{tabular}{rccccc}", "\\toprule", "$N$ & no screen & $t$-test, $\\alpha=0.05$ & $t$-test, $\\alpha=0.3$ & node-wise lasso & ANW \\\\", "\\midrule",
  sprintf("$1000$ & %s$^{a}$ & %s & %s & %s & %s \\\\", cell(1000, "none"), cell(1000, "GMTS05"), cell(1000, "GMTS30"), cell(1000, "NW"), cell(1000, "ANW")),
  sprintf("$400$  & %s$^{b}$ & %s & %s & %s & %s \\\\", cell(400, "none", 0), cell(400, "GMTS05"), cell(400, "GMTS30"), cell(400, "NW"), cell(400, "ANW")),
  sprintf("$250$  & not estimable$^{d}$ & not estimable & not estimable & %s & $=$ node-wise$^{c}$ \\\\", cell(250, "NW")),
  "\\bottomrule", "\\end{tabular}")
writeLines(L, "paper/tables/tab_k100.tex")
