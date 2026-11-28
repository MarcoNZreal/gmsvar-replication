# glasso_sim.R -- graphical lasso edge selection (path ROC, EBIC/BIC choice) on the scored cells.
# Usage (from gm_R/):  Rscript R/glasso_sim.R main|smoke [cores]
source("R/gm.R"); source("R/glasso.R")
suppressPackageStartupMessages(library(parallel))
MODEL_ID <- c(M1 = 1, M2 = 2, M1b = 3, K15 = 4, R7 = 5)
CS <- 10^seq(0, -3, length.out = 50)   # lambda = CS * lambda_max (largest |sample correlation|), decreasing

gl_cell <- function(mname, n, reps, seed = 2026) {
  ds <- design_set(mname); m <- ds[[1]]; k <- nrow(m$A0); p <- length(m$A); mm <- k * (p + 1)
  mask <- scored_mask(k, p); tmd <- lapply(ds, function(d) true_cig(d)$T[mask]); tm <- tmd[[1]]
  pen_s <- matrix(1, mm, mm); pen_s[(k + 1):mm, (k + 1):mm] <- 0     # variant S: lag-lag block unpenalised
  variants <- list(U = NULL, S = pen_s)
  set.seed(as.integer((seed + 91 + 7919 * MODEL_ID[[mname]] + 31 * n) %% 2147483000))
  nv <- length(variants)
  roc <- array(0, c(length(CS), 2, nv)); sel <- array(0, c(reps, 2, 4, nv)); auc <- matrix(0, reps, nv); tsec <- numeric(nv)
  for (r in seq_len(reps)) {
    i_ <- design_idx(ds, r); m <- ds[[i_]]; tm <- tmd[[i_]]
    X <- simulate_svar(m, n); G <- window_mat(X, p); N <- nrow(G); S <- cor(G)
    lams <- CS * max(abs(S[row(S) != col(S)]))
    for (v in seq_len(nv)) {
      t0 <- proc.time()[["elapsed"]]; path <- glasso_path(S, N, lams, pen = variants[[v]]); tsec[v] <- tsec[v] + proc.time()[["elapsed"]] - t0
      Em <- sapply(path, function(z) z$edges[mask])
      TP <- colSums(Em & tm); FP <- colSums(Em & !tm)
      roc[, , v] <- roc[, , v] + cbind(TP / sum(tm), FP / sum(!tm))
      entry <- apply(Em, 1, function(x) if (any(x)) which(x)[1] else length(CS) + 1)
      sc <- -entry; pos <- sc[tm]; neg <- sc[!tm]; rk <- rank(c(pos, neg))
      auc[r, v] <- (sum(rk[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg))
      for (g in 1:2) { l <- which.min(sapply(path, function(z) z$ebic[g])); sel[r, g, , v] <- c(TP[l], FP[l], sum(tm) - TP[l], sum(!tm) - FP[l]) }
    }
  }
  nm <- c("glasso", "glasso-S")
  summ <- do.call(rbind, lapply(seq_len(nv), function(v) do.call(rbind, lapply(1:2, function(g) {
    a <- sel[, g, , v]; tpr <- a[, 1] / (a[, 1] + a[, 3]); fpr <- a[, 2] / (a[, 2] + a[, 4])
    data.frame(model = mname, n = n, reps = reps, method = paste0(nm[v], c("-BIC", "-EBIC")[g]), auc = mean(auc[, v]),
               TPR = mean(tpr), FPR = mean(fpr), FWER = mean(a[, 2] > 0), SHD = mean(a[, 2] + a[, 3]), sec_per_path = tsec[v] / reps)
  }))))
  rocdf <- do.call(rbind, lapply(seq_len(nv), function(v) data.frame(model = mname, n = n, variant = nm[v], c = CS, TPR = roc[, 1, v] / reps, FPR = roc[, 2, v] / reps)))
  list(summary = summ, roc = rocdf)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE); tag <- args[1]; cores <- if (length(args) >= 2) as.integer(args[2]) else 2L
  plan <- list(); add <- function(mn, n, reps) plan[[length(plan) + 1]] <<- list(mn, n, reps)
  if (tag == "main") { for (n in c(100, 200, 500, 1000, 2000)) add("M1", n, 200); for (n in c(200, 500, 2000, 10000)) add("R7", n, 40) }
  if (tag == "smoke") { add("M1", 500, 5); add("R7", 500, 3) }
  only <- Sys.getenv("ONLY"); if (nzchar(only)) { plan <- Filter(function(a) a[[1]] == only, plan); tag <- paste0(tag, "_", only) }
  t0 <- Sys.time()
  res <- mclapply(plan, function(a) { o <- gl_cell(a[[1]], a[[2]], a[[3]])
    message(sprintf("%s n=%d reps=%d done (%.0fs)", a[[1]], a[[2]], a[[3]], as.numeric(Sys.time() - t0, units = "secs"))); o }, mc.cores = cores, mc.preschedule = FALSE)
  stopifnot(!any(vapply(res, inherits, logical(1), "try-error")))
  write.csv(do.call(rbind, lapply(res, `[[`, "summary")), sprintf("results/glasso_%s.csv", tag), row.names = FALSE)
  write.csv(do.call(rbind, lapply(res, `[[`, "roc")), sprintf("results/glasso_roc_%s.csv", tag), row.names = FALSE)
  cat("total", as.numeric(Sys.time() - t0, units = "secs"), "s\n")
}
