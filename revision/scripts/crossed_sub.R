# crossed.R -- search type x penalty with one common score and search space (review: "controlled search comparison").
# Usage: Rscript crossed.R <family> [cores]; one CSV per (family, design, n) in out/crossed/. Series are those of R/ebic_sim.R and R/ebic_more.R (same seeds).
source("scripts/arcsearch.R"); library(parallel)
a <- commandArgs(TRUE); famn <- a[1]; cores <- if (length(a) > 1) as.integer(a[2]) else 1L
dir.create("results/crossed", showWarnings = FALSE, recursive = TRUE)
fams <- list(R7 = list(k = 7, p = 3, D = 1:20, ns = c(500, 2000), run = c(500, 2000), mk = function(d) random_svar(7, 3, seed = 7000 + d, parents = 1.5, off1 = 12, off2 = 9)),
             K20 = list(k = 20, p = 2, D = 1:18, ns = c(300, 1000, 3000), run = c(300, 1000, 3000), mk = function(d) random_svar(20, 2, seed = 20000 + d)),
             K30 = list(k = 30, p = 2, D = 1:6, ns = c(300, 1000, 3000), run = 1000, mk = function(d) random_svar(30, 2, seed = 30000 + d)),
             K50 = list(k = 50, p = 2, D = 1:4, ns = 1000, run = 1000, mk = function(d) random_svar(50, 2, seed = 50000 + d)))
perturb <- function(par, k, m, r) { for (t in seq_len(r)) { i <- sample.int(k, 1)
    if (runif(1) < .5 && length(par[[i]])) par[[i]] <- par[[i]][-sample.int(length(par[[i]]), 1)] else { cand <- setdiff(seq_len(m), c(i, par[[i]])); j <- cand[sample.int(length(cand), 1)]
      if (j <= k) { A <- matrix(FALSE, k, k); for (u in seq_len(k)) { q <- par[[u]]; q <- q[q <= k]; if (length(q)) A[q, u] <- TRUE }; R <- A; for (v in seq_len(k)) R <- R | outer(R[, v], R[v, ]); if (R[i, j]) next }
      par[[i]] <- c(par[[i]], j) } }; par }
ils <- function(S, nv, k, pen, budget, seed) { set.seed(seed); t0 <- proc.time()[3]; best <- arc_search(S, nv, k, pen); m <- ncol(S); r <- max(3L, round(k / 6)); nst <- 0L
  while (proc.time()[3] - t0 < budget) { c2 <- arc_search(S, nv, k, pen, start = perturb(best$parents, k, m, r)); nst <- nst + 1L; if (c2$score < best$score - 1e-9) best <- c2 }
  best$iter <- nst; best }
one <- function(j) { F <- fams[[famn]]; d <- j$d; n <- j$n; f_out <- sprintf("results/crossed/%s_%d_%d.csv", famn, d, n); if (file.exists(f_out)) return(NULL)
  mo <- F$mk(d); tp <- true_parent_sets(mo); set.seed(77000 + 100 * d + match(n, F$ns) + 10 * F$k); Y <- scale(simulate_svar(mo, n), scale = FALSE)
  W <- win_cov(Y, F$p); k <- F$k; rows <- NULL
  rec <- function(g, meth, par, secs, extra = NA) { pen <- log(W$nv) + 2 * g * log(W$m - 1); dd <- dag_compare(par, tp, k, F$p)
    rows <<- rbind(rows, data.frame(fam = famn, k = k, design = d, n = n, gamma = g, method = meth, score = total_score(W$S, W$nv, par, pen), score_truth = total_score(W$S, W$nv, tp, pen),
      cc_FP = dd[["cc_FP"]], cc_FN = dd[["cc_FN"]], cl_FP = dd[["cl_FP"]], cl_FN = dd[["cl_FN"]], equiv = dd[["equiv"]], or_right = dd[["or_right"]], or_comp = dd[["or_comp"]], secs = secs, extra = extra)) }
  for (g in c(0, 0.5)) { pen <- log(W$nv) + 2 * g * log(W$m - 1)
    t_o <- system.time(o <- gmsvar:::learn_dag_heur(Y, F$p, k, NULL, restarts = 0, ebic_gamma = g))[3]; rec(g, "ordering (local)", o$parents, t_o)
    if (k <= 10) { t_f <- system.time(fu <- gmsvar:::learn_dag(Y, F$p, k, NULL, ebic_gamma = g))[3]; rec(g, "ordering (all)", fu$parents, t_f) }
    t1 <- system.time(h <- arc_search(W$S, W$nv, k, pen))[3]; rec(g, "arc: hill climbing", h$parents, t1, h$iter)
    t2 <- system.time(tb <- arc_search(W$S, W$nv, k, pen, tabu = 10L))[3]; rec(g, "arc: tabu", tb$parents, t2, tb$iter)
    st <- replicate(k, (k + 1):W$m, simplify = FALSE); t3 <- system.time(hs <- arc_search(W$S, W$nv, k, pen, start = st))[3]; rec(g, "arc: hill climbing, all lags at start", hs$parents, t3, hs$iter)
    bud <- max(t_o, if (k <= 10) t_f else 0); t4 <- system.time(il <- ils(W$S, W$nv, k, pen, bud, 1000 * d + n))[3]; rec(g, "arc: iterated hill climbing, equal time", il$parents, t4, il$iter) }
  write.csv(rows, f_out, row.names = FALSE); NULL }
F <- fams[[famn]]; jobs <- expand.grid(d = if (length(a) > 2) as.integer(strsplit(a[3], ",")[[1]]) else F$D, n = F$run); jobs <- jobs[order(jobs$n, jobs$d), ]
invisible(mclapply(split(jobs, seq_len(nrow(jobs))), function(j) one(as.list(j)), mc.cores = cores, mc.preschedule = FALSE))
