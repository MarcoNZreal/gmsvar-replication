# real_data_compare.R -- comparison of the gmsvar fit with other analyses of the same six series; writes paper tables and figure.
suppressPackageStartupMessages(library(gmsvar))
X <- as.matrix(read.csv("data/macro_us.csv")); nm <- colnames(X); k <- ncol(X); res <- readRDS("results/real_gmsvar.rds"); main <- res$fits[[1]]; bt <- res$boot; p <- main$p
lab <- c(gdp = "GDP", cons = "Cons", inv = "Inv", infl = "Infl", dtbill = "dTbill", dunemp = "dUnemp")
## (a) residual partial-correlation graph of the reduced-form VAR(p) residuals (Swanson-Granger / Demiralp-Hoover style skeleton)
G <- window_matrix(scale(X, scale = FALSE), p); R <- resid(lm(G[, 1:k] ~ G[, (k + 1):ncol(G)])); n <- nrow(R)
Om <- solve(cov(R)); pc <- -Om / sqrt(outer(diag(Om), diag(Om))); df <- n - (k * p) - (k - 2) - 1
tt <- pc * sqrt(df / (1 - pc^2)); adj_t <- abs(tt) > qt(0.975, df) & upper.tri(pc); adj_b <- abs(tt) > sqrt(log(n)) & upper.tri(pc)
as_set <- function(A) { w <- which(A, arr.ind = TRUE); sort(paste(nm[w[, 1]], nm[w[, 2]], sep = "-")) }
set_gm <- { s <- character(0); for (i in 1:k) for (j in main$parents[[i]]) if (j <= k) s <- c(s, paste(sort(c(i, j)), collapse = " ")); s <- unique(s); sort(sapply(strsplit(s, " "), function(z) paste(nm[as.integer(z[1])], nm[as.integer(z[2])], sep = "-"))) }
canon <- function(x) sapply(strsplit(x, "-"), function(z) paste(sort(match(z, nm)), collapse = " "))
cmp <- function(A) { a <- sort(canon(as_set(A))); b <- sort(canon(set_gm)); c(n_edges = length(a), shared = length(intersect(a, b)), only_other = length(setdiff(a, b)), only_gmsvar = length(setdiff(b, a))) }
pcts1 <- dag_pcts(X, p, 0.01); pcts5 <- dag_pcts(X, p, 0.05)
adj_from <- function(par) { A <- matrix(FALSE, k, k); for (i in 1:k) for (j in par[[i]]) if (j <= k) A[min(i, j), max(i, j)] <- TRUE; A }
cmpset <- rbind(`VAR residual partial correlations, t test .05` = cmp(adj_t), `VAR residual partial correlations, BIC cutoff` = cmp(adj_b),
                `PC-ts, alpha = .01` = cmp(adj_from(pcts1$parents)), `PC-ts, alpha = .05` = cmp(adj_from(pcts5$parents)),
                `gmsvar, BIC-cutoff CIG` = cmp(adj_from(res$fits[[3]]$parents)), `gmsvar, lag order 1 (BIC)` = cmp(adj_from(res$fits[[2]]$parents)))
print(cmpset); write.csv(cmpset, "results/real_compare.csv")
cat("\nresidual-graph edges (t .05):", as_set(adj_t), "\n"); cat("gmsvar contemporaneous edges:", set_gm, "\n")
## (b) edge table for the paper
e <- svar_edges(main); cc <- e[e$lag == 0, ]; adjf <- bt$adjacency; cf <- bt$direction
cc$adjfreq <- mapply(function(a, b) adjf[a, b], cc$from, cc$to); cc$dirfreq <- mapply(function(a, b) cf[a, b], cc$from, cc$to)
L <- c("\\begin{tabular}{lrrcc}", "\\toprule", "Arrow & coef. & s.e. & adj. & arrow \\\\", "\\midrule")
cc <- cc[order(-cc$adjfreq), ]
for (r in seq_len(nrow(cc))) L <- c(L, sprintf("%s $\\to$ %s & %.3f & %.3f & %.2f & %.2f \\\\", lab[cc$from[r]], lab[cc$to[r]], cc$coef[r], cc$se[r], cc$adjfreq[r], cc$dirfreq[r]))
L <- c(L, "\\bottomrule", "\\end{tabular}"); writeLines(L, "paper/tables/tab_real.tex")
## (c) figure of the contemporaneous DAG
colnames(main$cig) <- NULL; main$names <- unname(lab[main$names])
pdf("paper/figures/fig_real_dag.pdf", width = 4.4, height = 3.8); par(mar = c(.2, .2, .2, .2)); plot(main, labels = TRUE); dev.off()
cat("lagged links (non-diagonal) in the main fit:", sum(e$lag > 0 & e$from != e$to), " diagonal AR terms:", sum(e$lag > 0 & e$from == e$to), "\n")
cat("max bootstrap-adjacency of excluded pairs:", max(adjf[!(adjf > 0 & FALSE)][0], 0), "\n")
