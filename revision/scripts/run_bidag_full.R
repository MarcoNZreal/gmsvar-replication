# run_bidag.R -- BiDAG 2.1.4 (Suter et al. 2023) against gmsvar on a first-order design (BiDAG's dynamic networks are first order).
# BiDAG was built without its plotting dependency Rgraphviz (import removed; the learning code is untouched).
# Design: the R7 generator with one lag (20 designs, seeds 7100 + d), one series per design, n = 500 and 2000 (series seed 7900 + n + d).
# BiDAG: BGe score, iterativeMCMC() with default settings, maximum-scoring DAG; data = one row per transition (X_{t-1}, X_t), 2 slices.
#   "transition only": samestruct = FALSE, the transition structure (X_{t-1} -> X_t and within X_t) is learned on its own (the matching model);
#   "same structure":  samestruct = TRUE (package default), the first slice is assumed to have the internal structure of the later ones.
# Output convention checked on BiDAG's own example (scripts/bidag_check.R): compact 2k x 2k matrix, A[a, b] = 1 for a -> b, transition slice in the last k columns.
suppressMessages({library(gmsvar); library(BiDAG)}); k <- 7; m <- 2 * k; rows <- NULL
for (n in c(500, 2000)) for (d in 1:20) { mo <- random_svar(k, 1, seed = 7100 + d, parents = 1.5, off1 = 12); tp <- true_parent_sets(mo)
  set.seed(7900 + n + d); X <- scale(simulate_svar(mo, n), scale = FALSE)
  Tm <- matrix(FALSE, m, m); for (i in 1:k) for (j in tp[[i]]) Tm[i, j] <- Tm[j, i] <- TRUE                       # window index: current 1..k, lag k+1..2k
  cells <- which(upper.tri(Tm), arr.ind = TRUE); cells <- cells[cells[, 1] <= k, , drop = FALSE]; iscc <- cells[, 2] <= k
  dt <- gmsvar:::cpdag_cc(tp, k, m)                                                                             # dt[a, b]: a -> b compelled in the true class
  score <- function(meth, S, Dir, sec) { e <- S[cells] != Tm[cells]                                             # S: symmetric window skeleton; Dir[a, b]: a -> b claimed (k x k)
    rows <<- rbind(rows, data.frame(n = n, design = d, method = meth, err = sum(e), cc_err = sum(e[iscc]), cl_err = sum(e[!iscc]), FP = sum(S[cells] & !Tm[cells]), FN = sum(!S[cells] & Tm[cells]),
                                    comp = sum(dt), right = sum(Dir & dt), wrong = sum(t(Dir) & dt), cc_true = sum(Tm[1:k, 1:k]) / 2, sec = sec)) }
  for (g in c(0, 0.5)) { t0 <- proc.time()[3]; f <- gmsvar(X, p = 1, ebic_gamma = g); sec <- proc.time()[3] - t0
    S <- matrix(FALSE, m, m); for (i in 1:k) for (j in f$parents[[i]]) S[i, j] <- S[j, i] <- TRUE; score(if (g == 0) "gmsvar, BIC" else "gmsvar, extended BIC", S, f$compelled, sec) }
  D2 <- as.data.frame(cbind(X[1:(n - 1), ], X[2:n, ])); colnames(D2) <- c(paste0("v", 1:k), paste0("v", 1:k, ".2"))
  for (ss in c(FALSE, TRUE)) { set.seed(100 * d + n + ss); t0 <- proc.time()[3]
    B <- tryCatch({ sp <- scoreparameters("bge", D2, DBN = TRUE, dbnpar = list(samestruct = ss, slices = 2, b = 0)); as.matrix(getDAG(iterativeMCMC(sp, verbose = FALSE))) != 0 }, error = function(e) { message("BiDAG error: ", conditionMessage(e)); NULL })
    sec <- proc.time()[3] - t0; if (is.null(B)) next
    S <- matrix(FALSE, m, m); Dir <- matrix(FALSE, k, k)
    for (i in 1:k) for (j in 1:k) { if (B[k + j, k + i]) { S[i, j] <- S[j, i] <- TRUE; Dir[j, i] <- TRUE }                                   # within the transition slice: j -> i
      if (B[j, k + i]) S[i, k + j] <- S[k + j, i] <- TRUE }                                                                                  # X_j,t-1 -> X_i,t
    score(if (ss) "BiDAG, same structure (default)" else "BiDAG, transition only", S, Dir, sec) }
  write.csv(rows, "results/bidag_full_vs_gmsvar.csv", row.names = FALSE); cat(n, d, "\n") }
