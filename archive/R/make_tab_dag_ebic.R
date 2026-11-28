# make_tab_dag_ebic.R -- final versions of tab_dag_x.tex (Table 1) and tab_k15.tex (Table S2):
# takes the tables written by R/make_ext.R, drops the Model 1b rows of Table 1, and adds the extended-BIC
# results of R/dag_sim_ebic.R (results/dagebic_*.csv): an "EBIC" column after "no CIG" in Table 1 and
# "ext. BIC" rows (unscreened and oracle CIG) in Table S2.  Run after R/make_ext.R, from gm_R/.
eb <- do.call(rbind, lapply(Sys.glob("results/dagebic_*_n*.csv"), read.csv))
val <- function(mdl, n, mt, col) { v <- eb[eb$model == mdl & eb$n == n & eb$method == mt, col]; stopifnot(length(v) == 1); v }
f1 <- function(x) sprintf("%.1f", x); f2 <- function(x) sprintf("%.2f", x)

## Table 1
tx <- readLines("paper/tables/tab_dag_x.tex")
tx <- tx[!grepl("^1b &", tx)]
tx <- sub("\\begin{tabular}{llccccccccc}", "\\begin{tabular}{llcccccccccc}", tx, fixed = TRUE)
tx <- sub("no CIG & GMTS", "no CIG & EBIC & GMTS", tx, fixed = TRUE)
tx <- gsub("\\multicolumn{11}", "\\multicolumn{12}", tx, fixed = TRUE)
ins <- function(line, v) sub("^([^&]*&[^&]*&[^&]*& )", paste0("\\1", v, " & "), line)
for (i in seq_along(tx)) {
  m <- regmatches(tx[i], regexec("^(1|R7) & ([0-9{},]+) &", tx[i]))[[1]]
  if (length(m) == 0) next
  n <- as.numeric(gsub("[^0-9]", "", m[3]))
  tx[i] <- if (m[2] == "1") ins(tx[i], f2(val("M1", n, "EBIC", "equiv"))) else ins(tx[i], f1(val("R7", n, "EBIC", "SHD_skel")))
}
writeLines(tx, "paper/tables/tab_dag_x.tex")

## Table S2
tk <- readLines("paper/tables/tab_k15.tex"); out <- character(0); n <- NA
for (line in tk) {
  m <- regmatches(line, regexec("^([0-9{},]+) & no CIG &", line))[[1]]
  if (length(m)) n <- as.numeric(gsub("[^0-9]", "", m[2]))
  if (grepl("& no CIG &", line)) {
    out <- c(out, sub("& no CIG &", "& no CIG (BIC) &", line, fixed = TRUE),
             sprintf(" & no CIG, ext.\\ BIC & -- & -- & -- & %s & %.1f \\\\", f1(val("K15", n, "EBIC", "SHD_skel")), val("K15", n, "EBIC", "sec_per_fit")))
  } else if (grepl("& oracle CIG &", line)) {
    out <- c(out, sub("& oracle CIG &", "& oracle CIG (BIC) &", line, fixed = TRUE),
             sprintf(" & oracle CIG, ext.\\ BIC & -- & -- & -- & %s & %.1f \\\\", f1(val("K15", n, "EBIC-ORACLE", "SHD_skel")), val("K15", n, "EBIC-ORACLE", "sec_per_fit")))
  } else out <- c(out, line)
}
writeLines(out, "paper/tables/tab_k15.tex")
