# compelled_count.R -- how many contemporaneous arrows are compelled (a) by the window equivalence class (lagged parents included)
# and (b) by the contemporaneous graph alone (what a residual-only analysis can use). Truth DAGs of the simulation designs and the macro fit.
suppressPackageStartupMessages(library(gmsvar))
count <- function(tp, k, p) {
  m <- k * (p + 1); W <- gmsvar:::cpdag_cc(tp, k, m)                      # window: arrows compelled given lagged parents
  cc <- lapply(tp[seq_len(k)], function(P) P[P <= k]); Cc <- gmsvar:::cpdag_cc(cc, k, k)  # contemporaneous graph only
  ne <- sum(sapply(cc, length))
  c(edges = ne, window = sum(W), contemp_only = sum(Cc), lag_only = sum(W & !Cc), lost = sum(Cc & !W))
}
rows <- list()
for (r in 1:20) { m <- random_svar(7, 3, seed = 7000 + r, parents = 1.5, off1 = 12, off2 = 9); rows[[length(rows) + 1]] <- data.frame(design = paste0("R7-", r), k = 7, t(count(true_parent_sets(m), 7, 3))) }
m <- random_svar(15, 2, seed = 15015); rows[[length(rows) + 1]] <- data.frame(design = "K15", k = 15, t(count(true_parent_sets(m), 15, 2)))
for (r in 1:6) { m <- random_svar(30, 2, seed = 30000 + r); rows[[length(rows) + 1]] <- data.frame(design = paste0("K30-", r), k = 30, t(count(true_parent_sets(m), 30, 2))) }
X <- as.matrix(read.csv("data/macro_us.csv")); f <- gmsvar(X, p = 3); rows[[length(rows) + 1]] <- data.frame(design = "macro fit", k = 6, t(count(f$parents, 6, 3)))
res <- do.call(rbind, rows); write.csv(res, "results/compelled_count.csv", row.names = FALSE); print(res, row.names = FALSE)
g <- function(d) c(designs = nrow(d), edges = sum(d$edges), compelled_window = sum(d$window), compelled_contemp_only = sum(d$contemp_only), compelled_only_by_lags = sum(d$lag_only),
                   share_window = sum(d$window) / sum(d$edges), share_contemp_only = sum(d$contemp_only) / sum(d$edges))
cat("\nR7 (20 designs):\n"); print(round(g(res[grepl("^R7", res$design), ]), 3)); cat("K15:\n"); print(round(g(res[res$design == "K15", ]), 3)); cat("K30 (6):\n"); print(round(g(res[grepl("^K30", res$design), ]), 3)); cat("macro:\n"); print(round(g(res[res$design == "macro fit", ]), 3))
cat("\nR7 designs in which lagged parents compel at least one extra arrow:", sum(res$lag_only[grepl("^R7", res$design)] > 0), "of 20; any arrow compelled by contemporaneous graph but lost with lags:", sum(res$lost > 0), "\n")
