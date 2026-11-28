# screen_sim.R -- edge selection by penalised screens on the scored cells: glasso (uniform / lag-lag unpenalised), adaptive glasso (AGL),
# node-wise lasso (NW), adaptive node-wise lasso (ANW).  ROC along the path, AUC from entry order, and the BIC/EBIC-selected graph.
# Usage (from gm_R/):  Rscript R/screen_sim.R m1|m2|k15|smoke [cores]
source("R/gm.R"); source("R/glasso.R"); source("R/screens.R")
suppressPackageStartupMessages(library(parallel))
MODEL_ID <- c(M1 = 1, M2 = 2, M1b = 3, K15 = 4, R7 = 5)
CS <- 10^seq(0, -3, length.out = 50)
auc_entry <- function(Em, tm) {
  entry <- apply(Em, 1, function(x) if (any(x)) which(x)[1] else ncol(Em) + 1)
  sc <- -entry; pos <- sc[tm]; neg <- sc[!tm]; rk <- rank(c(pos, neg))
  (sum(rk[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg))
}

screen_cell <- function(mname, n, reps, seed = 2026) {
  ds <- design_set(mname); m <- ds[[1]]; k <- nrow(m$A0); p <- length(m$A); mm <- k * (p + 1)
  mask <- scored_mask(k, p); tmd <- lapply(ds, function(d) true_cig(d)$T[mask]); tm <- tmd[[1]]
  pen_s <- matrix(1, mm, mm); pen_s[(k + 1):mm, (k + 1):mm] <- 0
  VAR <- c("glasso", "glasso-S", "AGL", "NW", "ANW"); nv <- length(VAR)
  set.seed(as.integer((seed + 191 + 7919 * MODEL_ID[[mname]] + 31 * n) %% 2147483000))
  nl <- length(CS); roc <- array(0, c(nl, 2, nv)); sel <- array(0, c(reps, 4, nv)); auc <- matrix(0, reps, nv); tsec <- numeric(nv)
  cell_of <- function(E) E[mask]
  for (r in seq_len(reps)) {
    i_ <- design_idx(ds, r); m <- ds[[i_]]; tm <- tmd[[i_]]
    X <- simulate_svar(m, n); G <- window_mat(X, p); N <- nrow(G); S <- cor(G)
    for (v in seq_len(nv)) {
      t0 <- proc.time()[["elapsed"]]
      if (VAR[v] %in% c("glasso", "glasso-S")) {
        lams <- CS * max(abs(S[row(S) != col(S)])); path <- glasso_path(S, N, lams, pen = if (VAR[v] == "glasso") NULL else pen_s)
        Em <- sapply(path, function(z) z$edges[mask]); l <- which.min(sapply(path, function(z) z$ebic[2])); Esel <- path[[l]]$edges
      } else if (VAR[v] == "AGL") {
        W <- -cov2cor(solve(S)); diag(W) <- 1; Wt <- 1 / pmax(abs(W), 1e-6); Wt <- Wt / mean(Wt[row(Wt) != col(Wt)])
        lam0 <- max(abs(S[row(S) != col(S)]) / Wt[row(Wt) != col(Wt)]); lams <- lam0 * CS
        path <- glasso_path(S, N, lams, pen = Wt, diag0 = TRUE)
        Em <- sapply(path, function(z) z$edges[mask]); l <- which.min(sapply(path, function(z) z$ebic[2])); Esel <- path[[l]]$edges
      } else {
        o <- screen_path_nodewise(S, N, k, cs = CS, adaptive = (VAR[v] == "ANW"))
        Em <- sapply(seq_len(nl), function(l) { Z <- o$nz[, , l]; (Z | t(Z))[mask] }); Esel <- o$sel
      }
      tsec[v] <- tsec[v] + proc.time()[["elapsed"]] - t0
      TP <- colSums(Em & tm); FP <- colSums(Em & !tm); roc[, , v] <- roc[, , v] + cbind(TP / sum(tm), FP / sum(!tm))
      auc[r, v] <- auc_entry(Em, tm); e <- Esel[mask]
      sel[r, , v] <- c(sum(e & tm), sum(e & !tm), sum(!e & tm), sum(!e & !tm))
    }
  }
  summ <- do.call(rbind, lapply(seq_len(nv), function(v) { a <- sel[, , v]; tpr <- a[, 1] / (a[, 1] + a[, 3]); fpr <- a[, 2] / (a[, 2] + a[, 4])
    data.frame(model = mname, n = n, reps = reps, method = VAR[v], auc = mean(auc[, v]), TPR = mean(tpr), FPR = mean(fpr), FWER = mean(a[, 2] > 0),
               SHD = mean(a[, 2] + a[, 3]), sec_per_fit = tsec[v] / reps) }))
  rocdf <- do.call(rbind, lapply(seq_len(nv), function(v) data.frame(model = mname, n = n, variant = VAR[v], c = CS, TPR = roc[, 1, v] / reps, FPR = roc[, 2, v] / reps)))
  list(summary = summ, roc = rocdf)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE); tag <- args[1]; cores <- if (length(args) >= 2) as.integer(args[2]) else 2L
  plan <- list(); add <- function(mn, n, reps) plan[[length(plan) + 1]] <<- list(mn, n, reps)
  if (tag == "m1") for (mn in c("M1")) for (n in c(100, 200, 500, 1000, 2000)) add(mn, n, 200)
  if (tag == "m2") for (n in c(200, 500, 2000, 10000)) add("R7", n, 100)
  if (tag == "k15") for (n in c(300, 1000, 3000, 10000)) add("K15", n, 100)
  if (tag == "smoke") { add("M1", 500, 3); add("K15", 1000, 2) }
  t0 <- Sys.time()
  res <- mclapply(plan, function(a) { o <- screen_cell(a[[1]], a[[2]], a[[3]])
    message(sprintf("%s n=%d reps=%d done (%.0fs)", a[[1]], a[[2]], a[[3]], as.numeric(Sys.time() - t0, units = "secs"))); o }, mc.cores = cores, mc.preschedule = FALSE)
  stopifnot(!any(vapply(res, inherits, logical(1), "try-error")))
  write.csv(do.call(rbind, lapply(res, `[[`, "summary")), sprintf("results/screen_%s.csv", tag), row.names = FALSE)
  write.csv(do.call(rbind, lapply(res, `[[`, "roc")), sprintf("results/screen_roc_%s.csv", tag), row.names = FALSE)
  cat("total", as.numeric(Sys.time() - t0, units = "secs"), "s\n")
}
