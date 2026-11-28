# real_data_gmsvar.R -- six US macro series (statsmodels 'macrodata', 1959Q2-2009Q3), analysed with the gmsvar package.
# Usage (from gm_R/): Rscript R/real_data_gmsvar.R   -> results/real_gmsvar.log, results/real_*.csv
suppressPackageStartupMessages(library(gmsvar))
X <- as.matrix(read.csv("data/macro_us.csv")); nm <- colnames(X); k <- ncol(X)
o <- var_order(X, 6); cat(sprintf("N = %d, k = %d; lag order AIC %d, BIC %d, HQ %d\n", nrow(X), k, o$AIC, o$BIC, o$HQ))
fits <- list(`AIC p=3, no screen` = gmsvar(X, p = o$AIC), `BIC p=1, no screen` = gmsvar(X, p = o$BIC),
             `AIC p=3, BIC-cutoff CIG` = gmsvar(X, p = o$AIC, screen = "BIC"), `AIC p=3, GMTS .05 CIG` = gmsvar(X, p = o$AIC, screen = "GMTS-ua", alpha = 0.05))
for (nmf in names(fits)) { cat("\n=====", nmf, "=====\n"); print(summary(fits[[nmf]])) }
main <- fits[[1]]; e <- svar_edges(main); write.csv(e, "results/real_edges.csv", row.names = FALSE)
cat("\n--- bootstrap (moving blocks of 8, B = 2000, window rows) for the AIC model without screen ---\n")
bt <- gmsvar_boot(main, X, B = 2000, block = 8, seed = 2026)
adj <- bt$adjacency; rows <- NULL
for (i in 1:(k - 1)) for (j in (i + 1):k) rows <- rbind(rows, data.frame(a = nm[i], b = nm[j], adjacency = adj[i, j], a_to_b_compelled = bt$direction[i, j], b_to_a_compelled = bt$direction[j, i]))
rows <- rows[order(-rows$adjacency), ]; print(rows, digits = 2); write.csv(rows, "results/real_boot_cc.csv", row.names = FALSE)
lg <- do.call(rbind, lapply(seq_along(bt$lagged), function(l) { M <- bt$lagged[[l]]; data.frame(from = rep(nm, each = k), to = rep(nm, k), lag = l, freq = as.vector(t(M))) }))
lg <- lg[lg$freq > 0, ]; lg <- lg[order(-lg$freq), ]; cat("\nlagged links with bootstrap frequency >= 0.5:\n"); print(head(lg[lg$freq >= 0.5, ], 30), digits = 2); write.csv(lg, "results/real_boot_lag.csv", row.names = FALSE)
# agreement between the model variants (contemporaneous adjacencies and lagged links)
sk <- function(f) { s <- character(0); for (i in 1:k) for (j in f$parents[[i]]) s <- c(s, if (j <= k) paste("cc", min(i, j), max(i, j)) else paste("lag", i, (j - 1) %% k + 1, (j - 1) %/% k)); s }
cc <- function(f) grep("^cc", sk(f), value = TRUE)
cat("\ncontemporaneous adjacencies by variant:\n"); for (n in names(fits)) cat(sprintf("  %-26s %d: %s\n", n, length(cc(fits[[n]])), paste(sapply(strsplit(cc(fits[[n]]), " "), function(z) paste(nm[as.integer(z[2])], nm[as.integer(z[3])], sep = "-")), collapse = ", ")))
# impulse responses of the main model (one-sd structural shocks)
ir <- svar_irf(main, 12); saveRDS(ir, "results/real_irf.rds")
cat("\nimpact (h=0) and h=4 responses, rows = response, columns = shock:\n"); print(round(ir[, , 1], 2)); print(round(ir[, , 5], 2))
# 3-variable subset of the statsmodels documentation (gdp, cons, inv; VAR(2))
f3 <- gmsvar(X[, 1:3], p = 2); cat("\n===== statsmodels-documentation subset: gdp, cons, inv; VAR(2) =====\n"); print(summary(f3))
cat("Cholesky (gdp, cons, inv) would use all three contemporaneous links; residual correlations from the VAR(2): ")
G <- window_matrix(scale(X[, 1:3], scale = FALSE), 2); R <- resid(lm(G[, 1:3] ~ G[, 4:ncol(G)])); print(round(cor(R), 3))
saveRDS(list(fits = fits, boot = bt, f3 = f3, o = o), "results/real_gmsvar.rds")
