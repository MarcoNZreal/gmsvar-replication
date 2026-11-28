source("R/gm.R"); source("R/dag.R"); source("R/dag_heur.R")
set.seed(5)
# 1. fast backward elimination == reference implementation
ok <- TRUE
for (rep in 1:200) {
  q <- sample(3:12, 1); A <- matrix(rnorm(q * q), q); S <- crossprod(A) / q + diag(.1, q)
  i <- 1; cand <- sample(2:q, sample(1:(q - 1), 1)); nv <- 300
  a <- best_parents(S, i, cand, nv); b <- fast_best_parents(S, i, cand, nv)
  if (!identical(as.integer(a$par), as.integer(b$par)) || abs(a$score - b$score) > 1e-6) ok <- FALSE
}
cat(if (ok) "[PASS] fast_best_parents == best_parents (200 random problems)\n" else "[FAIL] fast_best_parents\n")
# 2. heuristic vs exact DP on Models 1 and 2 (same data)
for (mn in c("M1", "R7")) for (n in c(200, 2000)) {
  m <- get_model(mn); k <- nrow(m$A0); p <- length(m$A); tp <- true_parents(m)
  agree <- 0; equal_score <- 0; R <- if (mn == "M1") 20 else 6
  for (r in 1:R) {
    X <- simulate_svar(m, n)
    e <- learn_dag(X, p, k); h <- learn_dag_heur(X, p, k)
    agree <- agree + identical(e$parents, h$parents); equal_score <- equal_score + (h$score <= e$score + 1e-6)
  }
  cat(sprintf("%s n=%d: heuristic returns same parents as exact in %d/%d runs; score within 1e-6 of exact in %d/%d\n", mn, n, agree, R, equal_score, R))
}
