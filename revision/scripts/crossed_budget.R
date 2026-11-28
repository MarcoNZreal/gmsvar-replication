# crossed_budget.R -- R7: iterated hill climbing with 10 and 100 times the time of the search over all orderings
source("scripts/arcsearch.R"); src <- readLines("scripts/crossed.R"); eval(parse(text = src[grep("^perturb <-", src):(grep("^one <-", src) - 1)]))
rows <- NULL
for (n in c(500, 2000)) for (d in 1:20) { mo <- random_svar(7, 3, seed = 7000 + d, parents = 1.5, off1 = 12, off2 = 9); tp <- true_parent_sets(mo); set.seed(77000 + 100 * d + match(n, c(500, 2000)) + 70); Y <- scale(simulate_svar(mo, n), scale = FALSE); W <- win_cov(Y, 3)
  for (g in c(0, .5)) { pen <- log(W$nv) + 2 * g * log(W$m - 1); t_f <- system.time(fu <- gmsvar:::learn_dag(Y, 3, 7, NULL, ebic_gamma = g))[3]
    for (mult in c(10, 100)) { il <- ils(W$S, W$nv, 7, pen, mult * t_f, 1000 * d + n + mult); dd <- dag_compare(il$parents, tp, 7, 3)
      rows <- rbind(rows, data.frame(n = n, design = d, gamma = g, mult = mult, err = dd[["cc_FP"]] + dd[["cc_FN"]] + dd[["cl_FP"]] + dd[["cl_FN"]], gap_full = il$score - total_score(W$S, W$nv, fu$parents, pen), restarts = il$iter)) } }
  write.csv(rows, "results/crossed_budget_R7.csv", row.names = FALSE) }
