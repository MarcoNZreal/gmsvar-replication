# dag_sim.R -- DAG-level Monte Carlo: CIG (several cutoffs) -> DAG by BIC/DP, vs oracle CIG and no CIG.
# Usage (from gm_R/):  Rscript R/dag_sim.R m1|m2|sweep|sweep2|full2|smoke [cores]
source("R/gm.R"); source("R/dag.R"); source("R/glasso.R"); source("R/dag_heur.R"); source("R/screens.R"); source("R/pc_ts.R")
suppressPackageStartupMessages(library(parallel))

MODEL_ID <- c(M1 = 1, M2 = 2, M1b = 3, K15 = 4, R7 = 5)
KEYS <- c("cc_TP", "cc_FP", "cc_FN", "cc_TN", "cl_TP", "cl_FP", "cl_FN", "cl_TN", "equiv", "skel_exact",
          "or_comp", "or_right", "or_wrong", "or_undec", "or_missing")

dag_cell <- function(mname, n, reps, methods, seed) {
  ds <- design_set(mname); m <- ds[[1]]; k <- nrow(m$A0); p <- length(m$A); mm <- k * (p + 1)
  trd <- lapply(ds, function(d) { T0 <- true_cig(d)$T; list(tp = true_parents(d), Eor = T0 | t(T0)) })
  set.seed(as.integer((seed + 7 + 7919 * MODEL_ID[[mname]] + 31 * n) %% 2147483000))
  acc <- lapply(methods, function(x) matrix(0, reps, length(KEYS), dimnames = list(NULL, KEYS))); names(acc) <- methods
  tim <- setNames(numeric(length(methods)), methods)
  for (r in seq_len(reps)) {
    i_ <- design_idx(ds, r); m <- ds[[i_]]; tp <- trd[[i_]]$tp; Eor <- trd[[i_]]$Eor
    X <- simulate_svar(m, n)
    S <- cigts_stats(X, p)
    for (mt in methods) {
      t0 <- proc.time()[["elapsed"]]
      search <- if (k <= 7) learn_dag else learn_dag_heur
      if (startsWith(mt, "PC-ts")) {
        fit <- pc_ts(X, p, k, alpha = as.numeric(strsplit(mt, "@", fixed = TRUE)[[1]][2]))
      } else {
        if (mt == "FULL") E <- NULL
        else if (mt == "ORACLE") E <- Eor
        else if (mt == "GL-BIC") E <- glasso_graph(X, p, 1, "U", k)
        else if (mt == "GL-EBIC") E <- glasso_graph(X, p, 2, "U", k)
        else if (mt == "GLS-BIC") E <- glasso_graph(X, p, 1, "S", k)
        else if (mt == "GLS-EBIC") E <- glasso_graph(X, p, 2, "S", k)
        else if (mt %in% c("AGL", "NW", "ANW")) E <- screen_graph(X, p, k, mt)
        else {
          if (grepl("@", mt, fixed = TRUE)) { pr <- strsplit(mt, "@", fixed = TRUE)[[1]]; E <- select_edges(S, k, p, pr[1], alpha = as.numeric(pr[2])) }
          else E <- select_edges(S, k, p, mt)
          E <- E | t(E)
        }
        fit <- search(X, p, k, E)
      }
      tim[mt] <- tim[mt] + proc.time()[["elapsed"]] - t0
      acc[[mt]][r, ] <- dag_metrics(fit$parents, tp, k, mm)[KEYS]
    }
  }
  rows <- lapply(methods, function(mt) {
    a <- acc[[mt]]; s <- colSums(a)
    data.frame(model = mname, n = n, reps = reps, method = mt,
      equiv = mean(a[, "equiv"]), skel_exact = mean(a[, "skel_exact"]),
      cc_TPR = s["cc_TP"] / max(s["cc_TP"] + s["cc_FN"], 1), cc_FPR = s["cc_FP"] / max(s["cc_FP"] + s["cc_TN"], 1),
      cl_TPR = s["cl_TP"] / max(s["cl_TP"] + s["cl_FN"], 1), cl_FPR = s["cl_FP"] / max(s["cl_FP"] + s["cl_TN"], 1),
      SHD_skel = mean(a[, "cc_FP"] + a[, "cc_FN"] + a[, "cl_FP"] + a[, "cl_FN"]),
      or_right = s["or_right"] / max(s["or_comp"], 1), or_wrong = s["or_wrong"] / max(s["or_comp"], 1),
      or_undec = s["or_undec"] / max(s["or_comp"], 1), or_missing = s["or_missing"] / max(s["or_comp"], 1),
      sec_per_fit = tim[[mt]] / reps, row.names = NULL)
  })
  do.call(rbind, rows)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE); tag <- args[1]
  cores <- if (length(args) >= 2) as.integer(args[2]) else 2L
  cig_methods <- c("GMTS-ua", "GMTS-Bonf", "SIN", "BH", "BIC", "ORACLE")
  plan <- list(); add <- function(mn, n, reps, meth) plan[[length(plan) + 1]] <<- list(mn, n, reps, meth)
  if (tag == "m1")     for (mn in c("M1", "M1b")) for (n in c(100, 200, 500, 1000, 2000, 5000)) add(mn, n, 500, c(cig_methods, "FULL"))
  if (tag == "m2")     for (n in c(200, 500, 2000, 10000, 50000)) add("R7", n, 200, cig_methods)
  if (tag == "sweep")  for (mn in c("M1", "M1b")) for (n in c(100, 200, 500, 1000, 2000))
                         add(mn, n, 500, c(paste0("GMTS-ua@", c(0.01, 0.05, 0.1, 0.2, 0.3, 0.5)), "FULL", "ORACLE"))
  if (tag == "sweep2") for (n in c(200, 500, 2000, 10000)) add("R7", n, 100, c("GMTS-ua@0.05", "GMTS-ua@0.2", "GMTS-ua@0.5", "BH", "BIC", "ORACLE"))
  if (tag == "full2")  for (n in c(200, 500, 2000, 10000)) add("R7", n, 60, c("FULL", "GMTS-ua@0.05", "ORACLE"))
  if (tag == "gl1") for (mn in c("M1", "M1b")) for (n in c(100, 200, 500, 1000, 2000)) add(mn, n, 200, c("FULL", "GMTS-ua@0.05", "GL-BIC", "GL-EBIC", "GLS-EBIC", "ORACLE"))
  if (tag == "gl2") for (n in c(200, 500, 2000, 10000)) add("R7", n, 40, c("FULL", "GMTS-ua@0.05", "GL-BIC", "GL-EBIC", "GLS-EBIC", "ORACLE"))
  allm <- c("FULL", "GMTS-ua@0.05", "BIC", "SIN", "GL-BIC", "GL-EBIC", "AGL", "NW", "ANW", "PC-ts@0.01", "PC-ts@0.05", "ORACLE")
  if (tag == "x1") for (mn in c("M1", "M1b")) for (n in c(100, 200, 500, 1000, 2000)) add(mn, n, 200, allm)
  if (tag == "x2") for (n in c(200, 500, 2000, 10000)) add("R7", n, 100, allm)
  if (tag == "k15") for (n in c(300, 1000, 3000, 10000)) add("K15", n, 60, allm)
  if (tag == "xsmoke") { add("M1", 500, 3, allm); add("K15", 1000, 1, allm) }
  if (tag == "glsmoke") add("M1", 500, 5, c("FULL", "GMTS-ua@0.05", "GL-BIC", "GL-EBIC", "GLS-EBIC", "ORACLE"))
  if (tag == "smoke")  { add("M1", 500, 20, c(cig_methods, "FULL")); add("R7", 500, 5, c(cig_methods, "FULL")) }
  t0 <- Sys.time()
  res <- mclapply(plan, function(a) { o <- dag_cell(a[[1]], a[[2]], a[[3]], a[[4]], 2026)
                                      write.csv(o, sprintf("results/dag_%s_%s_n%d.csv", tag, a[[1]], a[[2]]), row.names = FALSE); message(sprintf("%s n=%d done (%.0fs)", a[[1]], a[[2]], as.numeric(Sys.time() - t0, units = "secs"))); o },
                  mc.cores = cores, mc.preschedule = FALSE)
  stopifnot(!any(vapply(res, inherits, logical(1), "try-error")))
  write.csv(do.call(rbind, res), sprintf("results/dag_%s.csv", tag), row.names = FALSE)
  cat("total", as.numeric(Sys.time() - t0, units = "secs"), "s\n")
}
