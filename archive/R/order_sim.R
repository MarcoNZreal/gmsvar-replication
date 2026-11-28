# order_sim.R -- unknown lag order: choose p by AIC/BIC/HQ, then run the pipeline; compare with known p.
# Usage (from gm_R/): Rscript R/order_sim.R [cores] [gamma]   (uses the gmsvar package for order selection and fitting)
#   gamma = 0 (default): BIC, the penalty of the submitted Supplement S6 -> results/order_sim.csv and results/order_<model>_n<n>.csv
#   gamma = 0.5: extended BIC, the software default from version 0.4.0     -> results/order_sim_g0.5.csv and results/order_g0.5_<model>_n<n>.csv
# The penalty is passed explicitly because the default of gmsvar() changed from the BIC to the extended BIC in version 0.4.0.
suppressPackageStartupMessages(library(parallel))
source("R/gm.R"); source("R/dag.R")
GAMMA <- 0   # extended-BIC parameter; 0 = BIC; set from the command line below
fit_pipeline <- function(X, p, screen) gmsvar::gmsvar(X, p = p, screen = screen, alpha = 0.05, ebic_gamma = GAMMA)$parents
edge_set <- function(par, k) {            # triples: contemporaneous pair (a,b,0) or lagged (i, v, l)
  e <- character(0)
  for (i in seq_len(k)) for (j in par[[i]]) { if (j <= k) e <- c(e, paste(min(i, j), max(i, j), 0)) else e <- c(e, paste(i, (j - 1) %% k + 1, (j - 1) %/% k)) }
  unique(e)
}
cell <- function(mn, n, reps, seed) {
  ds <- design_set(mn); m <- ds[[1]]; k <- nrow(m$A0); pt <- length(m$A); tps <- lapply(ds, function(d) edge_set(true_parents(d), k)); tp <- tps[[1]]
  set.seed(seed + n + 17 * k); res <- list()
  for (r in seq_len(reps)) {
    i_ <- design_idx(ds, r); m <- ds[[i_]]; tp <- tps[[i_]]
    X <- simulate_svar(m, n); ords <- gmsvar::var_order(X, pt + 3)
    ps <- c(known = pt, AIC = ords$AIC, BIC = ords$BIC, HQ = ords$HQ); memo <- list()
    for (ic in names(ps)) for (sc in c("none", "GMTS-ua")) {
      p <- max(ps[[ic]], 1); key <- paste(p, sc)
      if (is.null(memo[[key]])) memo[[key]] <- edge_set(fit_pipeline(X, p, sc), k)
      est <- memo[[key]]; res[[length(res) + 1]] <- data.frame(model = mn, n = n, rep = r, ic = ic, screen = sc, phat = ps[[ic]], err = length(setdiff(est, tp)) + length(setdiff(tp, est)))
    }
  }
  do.call(rbind, res)
}
if (sys.nframe() == 0) {
  cores <- as.integer(commandArgs(TRUE)[1]); if (is.na(cores)) cores <- 2L
  GAMMA <- as.numeric(commandArgs(TRUE)[2]); if (is.na(GAMMA)) GAMMA <- 0; sfx <- if (GAMMA == 0) "" else sprintf("_g%s", GAMMA)
  plan <- list(list("M1", 200, 200), list("M1", 500, 200), list("M1", 2000, 200), list("R7", 500, 40), list("R7", 2000, 40), list("K15", 1000, 20), list("K15", 3000, 20))
  out <- mclapply(plan, function(a) { o <- cell(a[[1]], a[[2]], a[[3]], 2026); write.csv(o, sprintf("results/order%s_%s_n%d.csv", sfx, a[[1]], a[[2]]), row.names = FALSE); message(a[[1]], " ", a[[2]], " done"); o }, mc.cores = cores, mc.preschedule = FALSE)
  write.csv(do.call(rbind, out), sprintf("results/order_sim%s.csv", sfx), row.names = FALSE)
}
