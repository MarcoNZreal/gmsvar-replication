d <- do.call(rbind, lapply(list.files("results/crossed", full.names = TRUE), read.csv))
d$err <- d$cc_FP + d$cc_FN + d$cl_FP + d$cl_FN; d$FP <- d$cc_FP + d$cl_FP; d$FN <- d$cc_FN + d$cl_FN; d$gap <- d$score - d$score_truth; d$pen <- ifelse(d$gamma == 0, "BIC", "EBIC")
write.csv(d, "results/crossed_all.csv", row.names = FALSE)
ag <- aggregate(cbind(err, FP, FN, cc = cc_FP + cc_FN, gap, secs) ~ method + pen + n + k, d, mean); nd <- aggregate(design ~ n + k, d[d$method == "arc: tabu" & d$gamma == 0, ], length); names(nd)[3] <- "designs"
ag <- merge(ag, nd); ag <- ag[order(ag$k, ag$n, ag$pen, ag$err), ]; options(width = 200); print(ag, digits = 3, row.names = FALSE)
# paired differences: best equal-time arc search minus ordering (local), and wins
w <- reshape(d[, c("fam", "design", "n", "pen", "method", "err", "score")], idvar = c("fam", "design", "n", "pen"), timevar = "method", direction = "wide")
cat("\npaired: errors of arc search minus ordering (local); s.e. across designs; share of designs where the arc search has the lower score\n")
for (meth in c("arc: hill climbing", "arc: tabu", "arc: iterated hill climbing, equal time")) { x <- w[[paste0("err.", meth)]] - w[["err.ordering (local)"]]; s <- w[[paste0("score.", meth)]] < w[["score.ordering (local)"]] - 1e-6
  r <- aggregate(cbind(diff = x, lower_score = s) ~ fam + n + pen, w, function(z) c(mean(z), sd(z) / sqrt(length(z)))); cat("--", meth, "\n"); print(data.frame(r[, 1:3], diff = round(r$diff[, 1], 1), se = round(r$diff[, 2], 1), arc_lower_score = round(r$lower_score[, 1], 2)), row.names = FALSE) }
# 2 x 2: search x penalty (errors), equal-time arc search
cat("\n2 x 2 (mean errors): ordering vs iterated arc search, BIC vs EBIC\n"); t2 <- aggregate(err ~ method + pen + fam + n, d[d$method %in% c("ordering (local)", "arc: iterated hill climbing, equal time"), ], mean); print(reshape(t2, idvar = c("fam", "n", "method"), timevar = "pen", direction = "wide"), digits = 3, row.names = FALSE)
