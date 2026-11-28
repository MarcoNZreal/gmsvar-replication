# real_data_sim.R -- parametric simulation from the SVAR fitted to the six US macro series (known truth).
# Truth: unscreened gmsvar fit (AIC p=3) to data/macro_us.csv, Gaussian innovations; n = 202 (the sample size), 500, 2000.
# Usage (from gm_R/): Rscript R/real_data_sim.R [R=100]  -> results/real_sim.csv, results/real_sim.log
suppressPackageStartupMessages({library(gmsvar); library(parallel)})
args <- commandArgs(TRUE); R <- if (length(args)) as.integer(args[1]) else 100L
X <- as.matrix(read.csv("data/macro_us.csv")); k <- ncol(X); p0 <- 3
truth_fit <- gmsvar(X, p = p0); m <- truth_fit$svar; tp <- truth_fit$parents; nm <- colnames(X)
variants <- list(A = list(lab = "true p, no screen", p = p0, screen = "none"),
                 B = list(lab = "AIC p, no screen", p = NULL, screen = "none"),
                 C = list(lab = "true p, GMTS .05 screen", p = p0, screen = "GMTS-ua"),
                 D = list(lab = "true p, BIC-cutoff screen", p = p0, screen = "BIC"))
one <- function(job) {
  n <- job$n; r <- job$r; set.seed(910000 + 1000 * match(n, c(202, 500, 2000)) + r)
  Y <- simulate_svar(m, n); out <- list()
  for (v in names(variants)) {
    V <- variants[[v]]
    f <- tryCatch(gmsvar(Y, p = V$p, pmax = 6, ic = "AIC", screen = V$screen, alpha = 0.05), error = function(e) NULL)
    if (is.null(f)) next
    est <- lapply(f$parents, function(P) P[P <= k * (p0 + 1)])
    d <- dag_compare(est, tp, k, p0)
    out[[v]] <- data.frame(n = n, rep = r, variant = v, p_hat = f$p, t(d), row.names = NULL)
  }
  do.call(rbind, out)
}
jobs <- expand.grid(n = c(202, 500, 2000), r = seq_len(R)); jobs <- split(jobs, seq_len(nrow(jobs)))
res <- do.call(rbind, mclapply(jobs, function(j) one(as.list(j)), mc.cores = 2))
write.csv(res, "results/real_sim.csv", row.names = FALSE)
agg <- aggregate(cbind(cc_FN, cc_FP, cl_FN, cl_FP, equiv, skel_exact, or_comp, or_right, or_wrong, or_undec, or_missing, p_hat) ~ n + variant, res, mean)
agg$cc_err <- agg$cc_FN + agg$cc_FP; agg$cl_err <- agg$cl_FN + agg$cl_FP
cat("Truth: contemporaneous links", sum(sapply(tp, function(P) sum(P <= k))), ", lagged links", sum(sapply(tp, function(P) sum(P > k))), ", compelled", sum(truth_fit$compelled), "\n")
print(agg[order(agg$n, agg$variant), c("n", "variant", "p_hat", "cc_err", "cl_err", "skel_exact", "equiv", "or_comp", "or_right", "or_wrong", "or_undec", "or_missing")], digits = 3)
