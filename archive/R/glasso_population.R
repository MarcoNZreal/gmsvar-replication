# Population diagnostic: ordering of the scored cells by the glasso path computed from the exact population
# correlation matrix of the window (infinite sample).  Not a sampling effect if the AUC is far from 1.
source("R/gm.R"); source("R/glasso.R")
out <- NULL
mods <- c(list(M1 = get_model("M1")), setNames(lapply(1:R7_NDES, r7_model), paste0("R7_", 1:R7_NDES)))
for (mn in names(mods)) {
  m <- mods[[mn]]; k <- nrow(m$A0); p <- length(m$A); mm <- k * (p + 1)
  Tt <- true_cig(m)$T; mask <- scored_mask(k, p); tm <- Tt[mask]
  G <- autocov_window(m); S <- cov2cor(G)
  for (v in c("U", "S")) {
    pen <- NULL; if (v == "S") { pen <- matrix(1, mm, mm); pen[(k + 1):mm, (k + 1):mm] <- 0 }
    lams <- max(abs(S[row(S) != col(S)])) * 10^seq(0, -4, length.out = 60)
    path <- glasso_path(S, 1e6, lams, pen = pen)
    Em <- sapply(path, function(z) z$edges[mask]); entry <- apply(Em, 1, function(x) if (any(x)) which(x)[1] else 61)
    sc <- -entry; pos <- sc[tm]; neg <- sc[!tm]; rk <- rank(c(pos, neg))
    auc <- (sum(rk[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg))
    # best achievable operating point along the path: max over lambda of TPR - FPR
    tpr <- colSums(Em & tm) / sum(tm); fpr <- colSums(Em & !tm) / sum(!tm)
    out <- rbind(out, data.frame(model = mn, variant = c(U = "glasso", S = "glasso-S")[v], auc_population = auc, best_youden = max(tpr - fpr),
                                 fpr_at_full_tpr = min(fpr[tpr >= 0.999], 1)))
  }
}
print(out); write.csv(out, "results/glasso_population.csv", row.names = FALSE)
