# macro_lag_sensitivity3.R -- a contemporaneous link a - b can be reversible only if a and b have the same lagged parents: a lagged parent
# of b that is not a parent of a forms a v-structure (L -> b <- a), and a lagged parent of a that is not adjacent to b orients a -> b by
# Meek's rule 1. For each arrow, add the missing lagged parents to a and to b (fitted contemporaneous directions kept), check that the
# arrow becomes reversible, and that dropping any one addition leaves it compelled (so the set is minimal).
suppressPackageStartupMessages(library(gmsvar)); M <- as.matrix(read.csv("../archive/data/macro_us.csv"))
f <- gmsvar(M, p = 3); k <- 6; m <- 24; par <- f$parents; nm <- colnames(M); e <- svar_edges(f)
lab <- function(v) if (v <= k) nm[v] else sprintf("%s(t-%d)", nm[(v - 1) %% k + 1], (v - 1) %/% k)
d0 <- gmsvar:::cpdag_cc(par, k, m); arrows <- which(d0, arr.ind = TRUE); out <- NULL
for (r in seq_len(nrow(arrows))) { a <- arrows[r, 1]; b <- arrows[r, 2]; la <- par[[a]][par[[a]] > k]; lb <- par[[b]][par[[b]] > k]
  adds <- rbind(if (length(setdiff(lb, la))) cbind(to = a, v = setdiff(lb, la)), if (length(setdiff(la, lb))) cbind(to = b, v = setdiff(la, lb)))
  comp <- function(rows) { q <- par; for (j in rows) q[[adds[j, 1]]] <- c(q[[adds[j, 1]]], adds[j, 2]); d <- gmsvar:::cpdag_cc(q, k, m); d[a, b] | d[b, a] }
  all_in <- comp(seq_len(nrow(adds))); minimal <- all(sapply(seq_len(nrow(adds)), function(j) comp(setdiff(seq_len(nrow(adds)), j))))
  x <- e$identified_by[e$from == nm[a] & e$to == nm[b] & e$lag == 0]
  out <- rbind(out, data.frame(arrow = paste(nm[a], "->", nm[b]), identified_by = if (length(x)) x[1] else NA, n_added = nrow(adds),
    added = paste(apply(adds, 1, function(z) paste(lab(z[2]), "->", nm[z[1]])), collapse = "; "), still_compelled = all_in, minimal = minimal)) }
print(out, right = FALSE); write.csv(out, "results/macrosens/macro_lag_sensitivity3.csv", row.names = FALSE)
