# run_tges.R -- TGES (Larsen, Ekstrom and Petersen 2025; code: github.com/tobiaselar/TGES, TGES_function.R, BIC score with tiers = lags)
# on the exported series of Table 2.  Usage (archive directory): Rscript run_tges.R /path/TGES_function.R <model> <n> [reps]
# optional 5th argument: first replication (to split a cell over processes; output then has the suffix _from<r0>)
# -> results/tges_<model>_<n>.csv, one row per series: skeleton errors on the scored cells, split, and direction of the true contemporaneous edges.
suppressMessages(library(pcalg)); args <- commandArgs(TRUE); suppressMessages(source(args[1])); mn <- args[2]; n <- as.integer(args[3])
cfg <- list(M1 = list(3, 2, 20), R7 = list(7, 3, 20), K15 = list(15, 2, 10)); k <- cfg[[mn]][[1]]; p <- cfg[[mn]][[2]]; reps <- if (length(args) > 3) as.integer(args[4]) else cfg[[mn]][[3]]; m <- k * (p + 1)
tiers <- p + 1 - rep(0:p, each = k); r0 <- if (length(args) > 4) as.integer(args[5]) else 1L
f_out <- sprintf("results/tges_%s_%d%s.csv", mn, n, if (r0 > 1) sprintf("_from%d", r0) else ""); rows <- NULL
for (r in r0:reps) { sfx <- if (mn == "R7") sprintf("R7_%d", r) else mn
  T <- as.matrix(read.table(sprintf("../archive/tig/truth_%s.txt", sfx))) != 0; D <- as.matrix(read.table(sprintf("../archive/tig/truthdir_%s.txt", sfx))) == 1      # D[i, j]: j -> i
  cells <- which(upper.tri(T), arr.ind = TRUE); cells <- cells[cells[, 1] <= k | cells[, 2] <= k, , drop = FALSE]; iscc <- cells[, 2] <= k
  X <- matrix(scan(sprintf("../archive/tig/%s_n%d_r%d.txt", mn, n, r), quiet = TRUE), n, k, byrow = TRUE)
  G <- do.call(cbind, lapply(0:p, function(l) X[(p - l + 1):(n - l), , drop = FALSE])); colnames(G) <- as.character(1:m); t0 <- proc.time()[3]
  fit <- tges(new("GaussL0penIntScoreORDER", order = tiers, data = G, use.cpp = FALSE)); sec <- proc.time()[3] - t0
  A <- as(fit, "matrix") != 0; S <- A | t(A); e <- S[cells] != T[cells]            # A[a, b]: edge a -> b (checked on the lag -> current edges below)
  lagdir <- c(sum(A[(k + 1):m, 1:k]), sum(A[1:k, (k + 1):m]))                       # lag -> current, current -> lag
  Ac <- A[1:k, 1:k]; right <- sum(t(Ac) & !Ac & D); wrong <- sum(Ac & !t(Ac) & D); undir <- sum(Ac & t(Ac) & D)
  rows <- rbind(rows, data.frame(model = mn, n = n, rep = r, err = sum(e), cc_err = sum(e[iscc]), cl_err = sum(e[!iscc]), FP = sum(S[cells] & !T[cells]), FN = sum(!S[cells] & T[cells]),
                                 cc_true = sum(D), dir_right = right, dir_wrong = wrong, dir_undirected = undir, lag_to_cur = lagdir[1], cur_to_lag = lagdir[2], sec = sec))
  write.csv(rows, f_out, row.names = FALSE); cat(sprintf("%s n=%d r=%d err=%d (%.0fs)\n", mn, n, r, sum(e), sec), flush = TRUE) }
