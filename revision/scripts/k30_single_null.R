# k30_single_null.R -- on the series of k30_check_050.R: does adding one null lagged parent to a true parent set lower the BIC?
suppressPackageStartupMessages(library(gmsvar)); stopifnot(packageVersion("gmsvar") == "0.5.0"); k <- 30; ns <- c(300, 1000, 3000); out <- NULL
for (d in 1:6) for (n in ns) {
  m <- random_svar(k, 2, seed = 30000 + d); tp <- true_parent_sets(m); set.seed(31000 + 10 * d + match(n, ns)); Y <- scale(simulate_svar(m, n), scale = FALSE)
  G <- gmsvar:::window_mat(Y, 2); nv <- nrow(G); Sg <- cov(G) * (nv - 1) / nv; mm <- ncol(G)
  rv <- function(i, P) if (length(P)) Sg[i, i] - sum(Sg[P, i] * solve(Sg[P, P, drop = FALSE], Sg[P, i])) else Sg[i, i]
  nodes_hit <- 0; adds <- 0; best <- c()
  for (i in 1:k) { P <- tp[[i]]; r0 <- rv(i, P); cand <- setdiff((k + 1):mm, P)
    dl <- sapply(cand, function(j) nv * log(rv(i, c(P, j)) / r0) + log(nv)); adds <- adds + sum(dl < 0); nodes_hit <- nodes_hit + any(dl < 0); best <- c(best, min(dl)) }
  out <- rbind(out, data.frame(design = d, n = n, N = nv, cand = mm - 1, nodes_lowered = nodes_hit, additions_lowering = adds, total_drop_best = sum(pmin(best, 0)))) }
print(out); print(aggregate(cbind(nodes_lowered, additions_lowering, total_drop_best) ~ n, out, mean))
write.csv(out, "results/k30_single_null.csv", row.names = FALSE)
