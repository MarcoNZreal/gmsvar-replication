# run_gmsvar_ext_ebic.R -- our search with the BIC and with the extended BIC (gamma = 0.5) on the exact series used for the external-package checks (tig/).
suppressPackageStartupMessages({library(gmsvar); library(parallel)})
cfg <- list(M1 = list(k = 3, p = 2, n = 500, R = 20), R7a = list(k = 7, p = 3, n = 500, R = 20), R7b = list(k = 7, p = 3, n = 2000, R = 20), K15 = list(k = 15, p = 2, n = 1000, R = 10))
res <- NULL
for (nm in names(cfg)) { C <- cfg[[nm]]; mdl <- sub("[ab]$", "", nm); m <- C$k * (C$p + 1)
  out <- mclapply(seq_len(C$R), function(r) {
    T <- as.matrix(read.table(if (mdl == "R7") sprintf("tig/truth_R7_%d.txt", r) else sprintf("tig/truth_%s.txt", mdl)))
    cells <- which(upper.tri(T), arr.ind = TRUE); cells <- cells[cells[, 1] <= C$k | cells[, 2] <= C$k, , drop = FALSE]
    X <- matrix(scan(sprintf("tig/%s_n%d_r%d.txt", mdl, C$n, r), quiet = TRUE), C$n, C$k, byrow = TRUE)
    sapply(c(0, 0.5), function(g) { f <- gmsvar(X, p = C$p, ebic_gamma = g)
      A <- matrix(FALSE, m, m); for (i in 1:C$k) for (j in f$parents[[i]]) A[i, j] <- A[j, i] <- TRUE; sum(A[cells] != (T[cells] != 0)) }) }, mc.cores = 2)
  e <- do.call(rbind, out); res <- rbind(res, data.frame(model = mdl, n = C$n, reps = C$R, bic = mean(e[, 1]), ebic = mean(e[, 2])))
  print(tail(res, 1)) }
write.csv(res, "results/ext_ours_ebic.csv", row.names = FALSE)
