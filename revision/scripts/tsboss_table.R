# tsboss_table.R -- LaTeX rows for the supplement table comparing TS-BOSS with our search (from compare_rows_*.csv)
r <- rbind(read.csv("results/tsboss/compare_rows_R7_dens28.csv"), read.csv("results/tsboss/compare_rows_k20.csv"))
r$set <- factor(r$set, c("R7", "dens28", "k20")); r$penalty <- factor(r$penalty, c("BIC", "EBIC"))
f1 <- function(x) formatC(x, format = "f", digits = 1); f2 <- function(x) formatC(x, format = "f", digits = 2)
out <- NULL
for (pen in levels(r$penalty)) for (s in levels(r$set)) for (n in sort(unique(r$n[r$set == s]))) {
  x <- r[r$set == s & r$n == n & r$penalty == pen, ]; o <- x[x$method == "ours", ]; t <- x[x$method == "TS-BOSS", ]
  key <- paste(o$d, o$r); t <- t[match(key, paste(t$d, t$r)), ]; de <- o$errors - t$errors; ds <- o$score_minus_true - t$score_minus_true
  dm <- tapply(de, o$d, mean)   # design means: the standard error is across designs
  pr <- function(z) round(100 * sum(z$correct) / sum(z$reported)); rc <- function(z) round(100 * sum(z$recall) / sum(z$true_comp))
  lab <- c(R7 = "R7", dens28 = "Dense lags", k20 = "$k=20$")[as.character(s)]
  out <- c(out, sprintf("%s & %s & %d & %s & %s & %s (%s) & %d / %d & %d / %d & %d / %d & %s / %s\\\\", if (pen == "BIC") "BIC" else "ext.\\ BIC", lab, n,
    f1(mean(o$errors)), f1(mean(t$errors)), f2(mean(de)), f2(sd(dm) / sqrt(length(dm))), pr(o), pr(t), rc(o), rc(t),
    round(100 * mean(ds < -1e-6)), round(100 * mean(ds > 1e-6)), f2(mean(o$seconds)), f2(mean(t$seconds)))) }
cat(out, sep = "\n")
