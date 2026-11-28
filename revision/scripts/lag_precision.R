# lag_precision.R -- for the series and extended-BIC fits of lag_density.R (same seeds): of the arrows the fit reports as compelled,
# how many are compelled in that direction in the true window class. Also recomputes right/wrong to check that the fits are those of Table 6.
suppressPackageStartupMessages(library(gmsvar)); k <- 7; p <- 3; m <- k * (p + 1)
src <- readLines("scripts/lag_density.R"); eval(parse(text = src[grep("^mk <- function", src):(grep("^rows <- NULL", src) - 1)]))
for (vname in sprintf("dens%02d", seq(0, 42, 7))) { vi <- 20L + match(vname, sprintf("dens%02d", seq(0, 42, 7))); rows <- NULL
  for (d in 1:20) { mo <- mk(d); tp <- true_parent_sets(mo); dt <- gmsvar:::cpdag_cc(tp, k, m)
    for (n in c(500, 2000)) for (r in 1:5) { set.seed(881000 + 1000 * vi + 10 * d + r + n); Y <- scale(simulate_svar(mo, n), scale = FALSE)
      fp <- gmsvar:::learn_dag(Y, p, k, NULL, ebic_gamma = 0.5)$parents; de <- gmsvar:::cpdag_cc(fp, k, m); o <- orient(de, adjc(fp), tp)
      rows <- rbind(rows, data.frame(variant = vname, design = d, n = n, rep = r, reported = sum(de), correct = sum(de & dt), reversed = sum(de & t(dt)),
        right = o[["right"]], wrong = o[["wrong"]], true_compelled = sum(dt))) } }
  write.csv(rows, sprintf("results/lagprec/%s.csv", vname), row.names = FALSE); cat(vname, "\n") }
