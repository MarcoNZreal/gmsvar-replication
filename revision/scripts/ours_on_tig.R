# our search on the exported Table 2 series: skeleton errors and direction of the true contemporaneous edges
suppressPackageStartupMessages(library(gmsvar))
cfg <- list(M1 = list(k = 3, p = 2, n = 500, R = 20), R7 = list(k = 7, p = 3, n = 500, R = 20), R7 = list(k = 7, p = 3, n = 2000, R = 20), K15 = list(k = 15, p = 2, n = 1000, R = 10)); res <- NULL
for (ci in seq_along(cfg)) { C <- cfg[[ci]]; mdl <- names(cfg)[ci]; k <- C$k; m <- k * (C$p + 1)
  for (r in seq_len(C$R)) { sfx <- if (mdl == "R7") sprintf("R7_%d", r) else mdl
    T <- as.matrix(read.table(sprintf("../archive/tig/truth_%s.txt", sfx))); D <- as.matrix(read.table(sprintf("../archive/tig/truthdir_%s.txt", sfx)))
    cells <- which(upper.tri(T), arr.ind = TRUE); cells <- cells[cells[, 1] <= k | cells[, 2] <= k, , drop = FALSE]
    X <- matrix(scan(sprintf("../archive/tig/%s_n%d_r%d.txt", mdl, C$n, r), quiet = TRUE), C$n, k, byrow = TRUE)
    for (g in c(0, 0.5)) { f <- gmsvar(X, p = C$p, ebic_gamma = g); A <- matrix(FALSE, m, m); for (i in 1:k) for (j in f$parents[[i]]) A[i, j] <- A[j, i] <- TRUE
      de <- gmsvar:::cpdag_cc(f$parents, k, m)      # de[a, b]: a -> b compelled
      res <- rbind(res, data.frame(model = mdl, n = C$n, rep = r, method = if (g == 0) "ours, BIC" else "ours, extended BIC", err = sum(A[cells] != (T[cells] != 0)),
                                   cc_true = sum(D), dir_right = sum(t(de) & D == 1), dir_wrong = sum(de & D == 1))) } } }
write.csv(res, "results/ours_on_tig.csv", row.names = FALSE)
a <- aggregate(cbind(err, cc_true, dir_right, dir_wrong) ~ method + n + model, res, mean); a$right <- a$dir_right / a$cc_true; a$wrong <- a$dir_wrong / a$cc_true; print(a, digits = 3)
