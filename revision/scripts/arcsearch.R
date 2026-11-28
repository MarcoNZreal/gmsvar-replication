# arcsearch.R -- arc-at-a-time searches (hill climbing, tabu) with EXACTLY the score and search space of gmsvar:
# conditional Gaussian likelihood of the current variables, penalty per parent log N + 2 gamma log(m - 1), lagged vertices without
# parents (lag block unscored), lag -> current arcs always allowed, contemporaneous arcs acyclic.  Moves: add, delete, reverse one arc.
suppressPackageStartupMessages(library(gmsvar))
win_cov <- function(Y, p) { G <- window_matrix(Y, p); nv <- nrow(G); list(S = cov(G) * (nv - 1) / nv, nv = nv, m = ncol(G)) }
node_rss <- function(S, i, P) if (!length(P)) S[i, i] else S[i, i] - sum(S[i, P] * solve(S[P, P, drop = FALSE], S[P, i]))
total_score <- function(S, nv, par, pen) sum(sapply(seq_along(par), function(i) nv * log(node_rss(S, i, par[[i]])) + length(par[[i]]) * pen))
arc_search <- function(S, nv, k, pen, tabu = 0L, max_tabu = 10L, start = NULL) {
  m <- ncol(S); dS <- diag(S); par <- if (is.null(start)) replicate(k, integer(0), simplify = FALSE) else start
  Dadd <- matrix(Inf, k, m); Ddel <- matrix(Inf, k, m); nsc <- numeric(k)
  upd <- function(i) { P <- par[[i]]
    if (!length(P)) { rss <- S[i, i]; ci <- S[i, ]; cjj <- dS; Ddel[i, ] <<- Inf
    } else { Om <- chol2inv(chol(S[P, P, drop = FALSE])); W <- Om %*% S[P, , drop = FALSE]; s <- S[i, P]; beta <- as.vector(Om %*% s); rss <- S[i, i] - sum(s * beta)
      ci <- S[i, ] - as.vector(s %*% W); cjj <- dS - colSums(S[P, , drop = FALSE] * W)
      Ddel[i, ] <<- Inf; Ddel[i, P] <<- nv * log((rss + beta^2 / diag(Om)) / rss) - pen }
    rn <- rss - ci^2 / cjj; rn[c(i, P)] <- NA; rn[!is.na(rn) & (rn <= 0 | cjj <= 1e-12 * dS)] <- NA
    a <- nv * log(rn / rss) + pen; a[is.na(a)] <- Inf; Dadd[i, ] <<- a; nsc[i] <<- nv * log(rss) + length(P) * pen }
  for (i in seq_len(k)) upd(i)
  key <- function(pl) paste(vapply(pl, function(P) paste(sort(P), collapse = ","), ""), collapse = "|")
  best <- list(par = par, score = sum(nsc)); tl <- character(0); stall <- 0L; iter <- 0L
  repeat { iter <- iter + 1L
    A <- matrix(FALSE, k, k); for (i in seq_len(k)) { q <- par[[i]]; q <- q[q <= k]; if (length(q)) A[q, i] <- TRUE }   # A[a,b]: a -> b
    R <- A; for (v in seq_len(k)) R <- R | outer(R[, v], R[v, ])                                                      # reachability
    add <- Dadd; add[, seq_len(k)][R] <- Inf                                 # adding j -> i illegal if i reaches j
    rev <- matrix(Inf, k, k)                                                    # rev[i, j]: reverse j -> i into i -> j
    for (i in seq_len(k)) for (j in par[[i]][par[[i]] <= k]) { ch <- setdiff(which(A[j, ]), i); if (!any(R[ch, i])) rev[i, j] <- Ddel[i, j] + Dadd[j, i] }
    mk <- function(ty, M) { w <- which(is.finite(M), arr.ind = TRUE); if (nrow(w)) cbind(ty, w, M[w]) else NULL }
    mv <- rbind(mk(1, add), mk(2, Ddel), mk(3, rev))
    if (is.null(mv) || !nrow(mv)) break
    mv <- mv[order(mv[, 4]), , drop = FALSE]; chosen <- NULL
    apply_move <- function(pl, r) { ty <- r[1]; i <- r[2]; j <- r[3]
      if (ty == 1) pl[[i]] <- c(pl[[i]], j) else if (ty == 2) pl[[i]] <- setdiff(pl[[i]], j) else { pl[[i]] <- setdiff(pl[[i]], j); pl[[j]] <- c(pl[[j]], i) }; pl }
    if (tabu == 0L) { if (mv[1, 4] < -1e-9) chosen <- mv[1, ] else break
    } else { for (q in seq_len(min(nrow(mv), 200L))) { if (!(key(apply_move(par, mv[q, ])) %in% tl)) { chosen <- mv[q, ]; break } }; if (is.null(chosen)) break }
    if (tabu > 0L) { tl <- c(tl, key(par)); if (length(tl) > tabu) tl <- tl[-1] }
    par <- apply_move(par, chosen); upd(chosen[2]); if (chosen[1] == 3) upd(chosen[3])
    sc <- sum(nsc)
    if (tabu > 0L) { if (sc < best$score - 1e-9) { best <- list(par = par, score = sc); stall <- 0L } else { stall <- stall + 1L; if (stall >= max_tabu) break } } else best <- list(par = par, score = sc)
  }
  list(parents = lapply(best$par, sort), score = best$score, iter = iter)
}
