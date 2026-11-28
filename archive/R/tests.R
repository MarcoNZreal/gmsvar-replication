# tests.R -- validation of the R port.  Run:  Rscript R/tests.R   (from the gm_R directory)
source("R/gm.R"); source("R/dag.R")
set.seed(1)
ok <- function(cond, label) cat(sprintf("[%s] %s\n", if (isTRUE(cond)) "PASS" else "FAIL", label))

## 1. stationarity (thesis Appendix B: min root modulus 1.291 for Model 1)
m1 <- model1(); m2 <- model2()
cat(sprintf("M1 companion max |eig| = %.4f (min root modulus %.3f)\n", max_modulus_root_inv(m1), 1 / max_modulus_root_inv(m1)))
cat(sprintf("M2 companion max |eig| = %.4f (min root modulus %.3f)\n", max_modulus_root_inv(m2), 1 / max_modulus_root_inv(m2)))
ok(abs(1 / max_modulus_root_inv(m1) - 1.291) < 0.001, "Model 1 root modulus matches thesis Appendix B (1.291)")

## 2. exact truth vs thesis Table 6.4 (rows = variables, cols = x_t, y_t, z_t; NA = 'x')
Tt <- true_cig(m1)$T
thesis <- list(xt = c(1, NA, NA), yt = c(1, 1, NA), zt = c(1, 0, 1), xt1 = c(1, 0, 0), yt1 = c(1, 1, 0),
               zt1 = c(1, 0, 1), xt2 = c(1, 1, 0), yt2 = c(0, 0, 0), zt2 = c(1, 1, 0))
mine <- lapply(1:9, function(i) sapply(1:3, function(cc) if (i <= 3 && cc > i) NA else if (i == cc) 1 else as.numeric(Tt[i, cc])))
ok(all(mapply(function(a, b) identical(as.numeric(a), as.numeric(b)), thesis, mine)), "Model 1 exact truth reproduces thesis Table 6.4")
M <- scored_mask(3, 2)
ok(sum(M) == 21 && sum(Tt & M) == 11, "Model 1: 21 scored cells, 11 true edges (thesis counted 24/14 incl. 3 diagonal cells)")

## 3. closed-form zero pattern agrees with population partial correlations; sample converges
R1 <- true_partial_corr(m1)
nd <- !diag(3)[, c(1:3, rep(1, 6))[1:9]] | TRUE
ok(all((abs(R1[1:3, ]) > 1e-9)[-c(1, 5, 9)] == Tt[1:3, ][-c(1, 5, 9)]), "Model 1: closed-form zeros agree with population partial correlations")
R2 <- true_partial_corr(m2); T2 <- true_cig(m2)$T
off <- !(row(T2[1:7, ]) == col(T2[1:7, ]))
ok(all(((abs(R2[1:7, ]) > 1e-9) == T2[1:7, ])[off]), "Model 2: closed-form zeros agree with population partial correlations")
X <- simulate_svar(m1, 4e5)
S <- cigts_stats(X, 2)
cat(sprintf("max |sample - population| partial corr (n=4e5): %.4f\n", max(abs(S$R[1:3, ] - R1[1:3, ]))))
ok(max(abs(S$R[1:3, ] - R1[1:3, ])) < 0.02, "sample partial correlations converge to population values")
M2 <- scored_mask(7, 3)
cat(sprintf("M2: %d scored cells, %d true edges; true-edge |pcorr| < .05: %d, < .02: %d\n", sum(M2), sum(T2 & M2),
            sum(abs(R2)[M2 & T2] < .05), sum(abs(R2)[M2 & T2] < .02)))

## 4. multiplicity numbers quoted in the paper
cat(sprintf("Bonferroni t crit M=36, df=465: %.3f ; unadjusted FWER with 22 nulls: %.3f\n", qt(1 - .05 / 36 / 2, 465), 1 - .95^22))

## 5. Meek rules R1-R3 vs brute-force equivalence class on random DAGs
acyclic <- function(par, k) {
  state <- integer(k)
  visit <- function(i) {
    if (state[i] == 1) return(FALSE); if (state[i] == 2) return(TRUE)
    state[i] <<- 1L
    for (j in par[[i]]) if (j <= k && !visit(j)) return(FALSE)
    state[i] <<- 2L; TRUE
  }
  all(vapply(seq_len(k), visit, logical(1)))
}
brute_compelled <- function(par_true, k, m) {
  cc <- list()
  for (a in 1:(k - 1)) for (b in (a + 1):k) if (a %in% par_true[[b]] || b %in% par_true[[a]]) cc[[length(cc) + 1]] <- c(a, b)
  lagpar <- lapply(1:k, function(i) par_true[[i]][par_true[[i]] > k])
  comp <- NULL
  grid <- as.matrix(expand.grid(rep(list(0:1), length(cc))))
  if (length(cc) == 0) grid <- matrix(0, 1, 0)
  for (r in seq_len(nrow(grid))) {
    par <- lagpar
    for (q in seq_along(cc)) { a <- cc[[q]][1]; b <- cc[[q]][2]
      if (grid[r, q] == 1) par[[b]] <- c(par[[b]], a) else par[[a]] <- c(par[[a]], b) }
    par <- lapply(par, sort)
    if (acyclic(par, k) && equivalent(par, par_true, k, m)) {
      s <- unlist(lapply(1:k, function(i) { pa <- par[[i]][par[[i]] <= k]
                                           if (length(pa)) paste(pa, i) else character(0) }))
      if (is.null(s)) s <- character(0)
      comp <- if (is.null(comp)) s else intersect(comp, s)
    }
  }
  comp
}
ntest <- 300; agree <- 0
for (tr in seq_len(ntest)) {
  k <- sample(3:5, 1); m <- k * 3
  ord <- sample(k); par <- vector("list", k)
  for (pos in seq_len(k)) {
    i <- ord[pos]
    P <- c(ord[seq_len(pos - 1)][runif(pos - 1) < .5], ((k + 1):m)[runif(m - k) < .2])
    par[[i]] <- sort(P)
  }
  dr <- cpdag_cc(par, k, m)
  idx <- which(dr, arr.ind = TRUE)
  mine <- if (nrow(idx)) paste(idx[, 1], idx[, 2]) else character(0)
  bf <- brute_compelled(par, k, m)
  if (setequal(mine, bf)) agree <- agree + 1
}
ok(agree == ntest, sprintf("Meek R1-R3 vs brute force: %d/%d agree", agree, ntest))

## 6. DAG recovery on Model 1 at large n
tp <- true_parents(m1)
Xs <- simulate_svar(m1, 20000)
fit <- learn_dag(Xs, 2, 3, NULL)
ok(equivalent(fit$parents, tp, 3, 9), "Model 1, n = 20000, no CIG: DAG class recovered")
S <- cigts_stats(Xs, 2); E <- select_edges(S, 3, 2, "SIN")
fit2 <- learn_dag(Xs, 2, 3, E)
ok(equivalent(fit2$parents, tp, 3, 9), "Model 1, n = 20000, SIN-CIG candidates: DAG class recovered")

## 7. selection rules: matched ranking.  |t| and |z| are monotone in |r| at fixed df
S <- cigts_stats(simulate_svar(m2, 500), 3); U <- all_pairs_mask(S$m)
ok(identical(order(S$pt[U]), order(S$pz[U])) || cor(rank(S$pt[U]), rank(S$pz[U])) > 0.999999,
   "t-based and Fisher-z p-values induce the same edge ranking")
