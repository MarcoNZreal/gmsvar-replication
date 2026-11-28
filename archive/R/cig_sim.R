# cig_sim.R -- CIG-level Monte Carlo: GMTS (t), Bonferroni/Sidak, SIN-style, BH, BIC cutoff.
# Usage (from gm_R/):  Rscript R/cig_sim.R main|m1b|nongauss|smoke [cores]
source("R/gm.R")
suppressPackageStartupMessages(library(parallel))

METHODS <- c("GMTS-ua", "GMTS-Bonf", "GMTS-BonfS", "GMTS-Sidak", "SIN", "BH", "BIC")
ALPHAS  <- 10^seq(-12, log10(0.5), length.out = 31)
MODEL_ID <- c(M1 = 1, M2 = 2, M1b = 3, K15 = 4, R7 = 5)

cell_seed <- function(seed, mname, n, errors) as.integer((seed + 7919 * MODEL_ID[[mname]] + 31 * n + (errors == "t") * 104729) %% 2147483000)

auc_from_scores <- function(score, truth) {      # Mann-Whitney AUC of |pcorr|
  pos <- score[truth]; neg <- score[!truth]
  if (length(pos) == 0 || length(neg) == 0) return(NA_real_)
  r <- rank(c(pos, neg))
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg))
}

cig_cell <- function(mname, n, reps, seed, errors = "gaussian") {
  ds <- design_set(mname); m <- ds[[1]]; k <- nrow(m$A0); p <- length(m$A); mask <- scored_mask(k, p)
  tr <- lapply(ds, function(mm) { T0 <- true_cig(mm)$T; list(Tt = T0, strong = mask & T0 & abs(true_partial_corr(mm)) >= 0.1) })
  Tt <- tr[[1]]$Tt; strong <- tr[[1]]$strong
  set.seed(cell_seed(seed, mname, n, errors))
  acc <- lapply(METHODS, function(x) matrix(0L, reps, 4)); names(acc) <- METHODS
  strong_hit <- lapply(METHODS, function(x) numeric(reps)); names(strong_hit) <- METHODS
  auc <- numeric(reps); roc <- matrix(0, length(ALPHAS), 2)
  tm <- Tt[mask]
  for (r in seq_len(reps)) {
    i_ <- design_idx(ds, r); m <- ds[[i_]]; Tt <- tr[[i_]]$Tt; strong <- tr[[i_]]$strong; tm <- Tt[mask]
    X <- simulate_svar(m, n, errors = errors)
    S <- cigts_stats(X, p)
    for (mt in METHODS) {
      E <- select_edges(S, k, p, mt)
      acc[[mt]][r, ] <- confusion(E, Tt, mask)
      strong_hit[[mt]][r] <- sum(E & strong) / max(sum(strong), 1)
    }
    auc[r] <- auc_from_scores(abs(S$R)[mask], tm)
    Em <- outer(S$pt[mask], ALPHAS, "<")
    TP <- colSums(Em & tm); FP <- colSums(Em & !tm)
    FN <- sum(tm) - TP;      TN <- sum(!tm) - FP
    roc <- roc + cbind(TP / (TP + FN), FP / (FP + TN))
  }
  roc <- roc / reps
  rows <- lapply(METHODS, function(mt) {
    cc <- acc[[mt]]; TP <- cc[, 1]; FP <- cc[, 2]; FN <- cc[, 3]; TN <- cc[, 4]
    tpr <- TP / (TP + FN); fpr <- FP / (FP + TN)
    fdr <- ifelse(TP + FP > 0, FP / pmax(TP + FP, 1), 0)
    data.frame(model = mname, errors = errors, n = n, reps = reps, method = mt, auc = mean(auc, na.rm = TRUE),
               TPR = mean(tpr), TPR_sd = sd(tpr), FPR = mean(fpr), FPR_sd = sd(fpr),
               TNR = 1 - mean(fpr), FNR = 1 - mean(tpr), FDR = mean(fdr),
               FWER = mean(FP > 0), exact = mean(FP == 0 & FN == 0), SHD = mean(FP + FN),
               TPR_strong = mean(strong_hit[[mt]]), TPR_thesisconv = mean((TP + k) / (TP + FN + k)))
  })
  list(summary = do.call(rbind, rows),
       roc = data.frame(model = mname, errors = errors, n = n, alpha = ALPHAS, TPR = roc[, 1], FPR = roc[, 2]))
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE); tag <- args[1]
  cores <- if (length(args) >= 2) as.integer(args[2]) else 2L
  grid <- list(c(100, 1000), c(200, 1000), c(500, 1000), c(1000, 1000), c(2000, 1000),
               c(5000, 500), c(10000, 300), c(20000, 200), c(50000, 200))
  plan <- list()
  add <- function(mname, n, reps, errors = "gaussian") plan[[length(plan) + 1]] <<- list(mname, n, reps, errors)
  if (tag == "main")     for (mn in c("M1", "R7")) for (g in grid) add(mn, g[1], g[2])
  if (tag == "m1b")      for (g in grid) add("M1b", g[1], g[2])
  if (tag == "nongauss") for (mn in c("M1", "R7")) for (n in c(200, 500, 2000)) add(mn, n, 500, "t")
  if (tag == "k15")      for (n in c(300, 1000, 3000, 10000)) add("K15", n, 200)
  if (tag == "smoke")    { add("M1", 500, 50); add("R7", 500, 50) }
  only <- Sys.getenv("ONLY"); if (nzchar(only)) { plan <- Filter(function(a) a[[1]] == only, plan); tag <- paste0(tag, "_", only) }
  t0 <- Sys.time()
  res <- mclapply(plan, function(a) { o <- cig_cell(a[[1]], a[[2]], a[[3]], 2026, a[[4]])
                                      message(sprintf("%s n=%d reps=%d done (%.0fs)", a[[1]], a[[2]], a[[3]], as.numeric(Sys.time() - t0, units = "secs"))); o },
                  mc.cores = cores, mc.preschedule = FALSE)
  stopifnot(!any(vapply(res, inherits, logical(1), "try-error")))
  write.csv(do.call(rbind, lapply(res, `[[`, "summary")), sprintf("results/cig_%s.csv", tag), row.names = FALSE)
  write.csv(do.call(rbind, lapply(res, `[[`, "roc")), sprintf("results/cig_roc_%s.csv", tag), row.names = FALSE)
  cat("total", as.numeric(Sys.time() - t0, units = "secs"), "s\n")
}
