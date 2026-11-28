# lag_designs.R -- less favourable lag structures (review p. 8, "High"): same contemporaneous DAGs as R7, different lag structure / variances.
# Usage: Rscript lag_designs.R <variant> ; out/lagdes/<variant>.csv (one row per series, n, method) and <variant>_designs.csv
suppressPackageStartupMessages(library(gmsvar)); k <- 7; p <- 3; m <- k * (p + 1)
vname <- commandArgs(TRUE)[1]; variants <- c("baseline", "own_lags", "dense_lag1", "no_lags", "weak_dynamics", "strong_ar", "unequal_var"); vi <- match(vname, variants)
mk <- function(d) { b <- random_svar(k, p, seed = 7000 + d, parents = 1.5, off1 = 12, off2 = 9); set.seed(880000 + 100 * vi + d); Z <- matrix(0, k, k); maxroot <- 0.9
  sg <- function(n) sample(c(-1, 1), n, TRUE); offd <- setdiff(seq_len(k * k), seq(1, k * k, by = k + 1))
  if (vname == "own_lags") b$A <- list(diag(runif(k, .35, .6)), Z, Z)
  if (vname == "dense_lag1") { A1 <- matrix(sg(k * k) * runif(k * k, .15, .35), k, k); diag(A1) <- runif(k, .35, .6); b$A <- list(A1, Z, Z) }
  if (vname == "no_lags") b$A <- list(Z, Z, Z)
  if (vname == "weak_dynamics") { A1 <- diag(runif(k, .05, .2)); i1 <- sample(offd, 12); A1[i1] <- sg(12) * runif(12, .05, .15)
    A2 <- Z; i2 <- sample(k * k, 9); A2[i2] <- sg(9) * runif(9, .03, .1); A3 <- Z; i3 <- sample(k * k, 9); A3[i3] <- sg(9) * runif(9, .03, .1); b$A <- list(A1, A2, A3) }
  if (vname == "strong_ar") { diag(b$A[[1]]) <- runif(k, .7, .85); maxroot <- 0.97 }
  if (vname == "unequal_var") b$sig2 <- exp(runif(k, log(.05), log(5)))
  repeat { if (gmsvar:::max_modulus_root_inv(b) < maxroot) break; b$A <- lapply(b$A, function(a) a * 0.9) }; b }
adjc <- function(par) { A <- matrix(FALSE, k, k); for (i in 1:k) { q <- par[[i]]; q <- q[q <= k]; A[i, q] <- A[q, i] <- TRUE }; A }
# de: k x k compelled arrows claimed by the estimate; Ae: its contemporaneous adjacency; truth: window equivalence class of tp
orient <- function(de, Ae, tp) { dt <- gmsvar:::cpdag_cc(tp, k, m); At <- adjc(tp)
  o <- c(comp = 0, right = 0, wrong = 0, undec = 0, miss = 0, free = 0, free_oriented = 0)
  for (a in 1:(k - 1)) for (b in (a + 1):k) if (At[a, b]) { if (dt[a, b] || dt[b, a]) { o["comp"] <- o["comp"] + 1; x <- if (dt[a, b]) c(a, b) else c(b, a)
        if (!Ae[a, b]) o["miss"] <- o["miss"] + 1 else if (de[x[1], x[2]]) o["right"] <- o["right"] + 1 else if (de[x[2], x[1]]) o["wrong"] <- o["wrong"] + 1 else o["undec"] <- o["undec"] + 1
      } else { o["free"] <- o["free"] + 1; if (Ae[a, b] && (de[a, b] || de[b, a])) o["free_oriented"] <- o["free_oriented"] + 1 } }
  o }
rows <- NULL; des <- NULL
for (d in 1:20) { mo <- mk(d); tp <- true_parent_sets(mo); cc <- lapply(tp, function(P) P[P <= k])
  des <- rbind(des, data.frame(variant = vname, design = d, cc_edges = sum(lengths(cc)), lag_edges = sum(lengths(tp)) - sum(lengths(cc)), compelled_window = sum(gmsvar:::cpdag_cc(tp, k, m)),
                               compelled_contemp_only = sum(gmsvar:::cpdag_cc(cc, k, k)), root = gmsvar:::max_modulus_root_inv(mo), diag1 = mean(abs(diag(mo$A[[1]]))), var_ratio = max(mo$sig2) / min(mo$sig2)))
  for (n in c(500, 2000)) for (r in 1:5) { set.seed(881000 + 1000 * vi + 10 * d + r + n); Y <- scale(simulate_svar(mo, n), scale = FALSE)
    fits <- list(BIC = gmsvar:::learn_dag(Y, p, k, NULL, ebic_gamma = 0)$parents, EBIC = gmsvar:::learn_dag(Y, p, k, NULL, ebic_gamma = 0.5)$parents,
                 `EBIC + t-test screen` = gmsvar:::learn_dag(Y, p, k, cig_estimate(Y, p, "GMTS-ua", alpha = 0.05), ebic_gamma = 0.5)$parents)
    G <- gmsvar::window_matrix(Y, p); R <- resid(lm(G[, 1:k] ~ G[, (k + 1):m])); fr <- gmsvar:::learn_dag(R, 0, k, NULL, ebic_gamma = 0.5)$parents
    add <- function(meth, par, de, cl = TRUE) { A <- adjc(par); At <- adjc(tp); ut <- upper.tri(A); o <- orient(de, A, tp)
      lagp <- function(P) lapply(P, function(x) x[x > k]); clFP <- if (cl) sum(mapply(function(e, t) length(setdiff(e, t)), lagp(par), lagp(tp))) else NA; clFN <- if (cl) sum(mapply(function(e, t) length(setdiff(t, e)), lagp(par), lagp(tp))) else NA
      rows <<- rbind(rows, data.frame(variant = vname, design = d, n = n, rep = r, method = meth, cc_FP = sum(A[ut] & !At[ut]), cc_FN = sum(!A[ut] & At[ut]), cl_FP = clFP, cl_FN = clFN, t(o))) }
    for (meth in names(fits)) add(meth, fits[[meth]], gmsvar:::cpdag_cc(fits[[meth]], k, m))
    add("EBIC, arrows from contemporaneous graph only", fits$EBIC, gmsvar:::cpdag_cc(lapply(fits$EBIC, function(P) P[P <= k]), k, k))
    add("residual search, EBIC", fr, gmsvar:::cpdag_cc(fr, k, k), cl = FALSE) } }
write.csv(rows, sprintf("results/lagdes/%s.csv", vname), row.names = FALSE); write.csv(des, sprintf("results/lagdes/%s_designs.csv", vname), row.names = FALSE)
