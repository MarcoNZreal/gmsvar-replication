# Recovery, links kept and search size for 3 to 6 series with two lags, and
# computing times for 6 to 12 series. Run: Rscript --vanilla simulations.R
# A new random model is drawn for every series. Each setting has its own seed,
# so the number of cores does not change the results (times do vary).
source("functions.R"); load_c(); RNGkind("Mersenne-Twister", "Inversion", "Rejection")
dir.create("results", showWarnings = FALSE)
R <- 10000
jobs <- expand.grid(N = c(200, 1000, 5000), k = 3:6); jobs$seed <- 27000 + seq_len(nrow(jobs))
cores <- if (.Platform$OS.type == "windows") 1L else parallel::detectCores()
one <- function(i) { set.seed(jobs$seed[i])
  do.call(rbind, lapply(seq_len(R), function(r) cbind(rep = r, replicate_one(jobs$k[i], jobs$N[i])))) }
res <- parallel::mclapply(rev(seq_len(nrow(jobs))), one, mc.cores = cores, mc.preschedule = FALSE)
stopifnot(!vapply(res, inherits, TRUE, "try-error"))
x <- do.call(rbind, rev(res)); x$method <- factor(x$method, METHODS)
x$errors <- x$missed + x$extra
s <- aggregate(x[c("links", "recovery", "retained", "kept", "log10cand", "missed", "extra", "errors", "regressions")],
               x[c("method", "N", "k")], mean)
write.csv(s[c(3, 2, 1, 4:12)], "results/summary.csv", row.names = FALSE)
# near cancellation arising by chance: smallest true partial correlation
n <- x[x$method == "none", ]
n$below <- n$rho.min < sqrt(log(n$N) / n$N)
b <- x[x$method == "bic", ]; o <- x[x$method == "order", ]
d <- data.frame(n[c("k", "N")], below = n$below, diff.bic = b$recovery - n$recovery, diff.order = o$recovery - n$recovery,
  err.bic = b$errors - n$errors, err.order = o$errors - n$errors,
  ext.minus.order = x$recovery[x$method == "none.ext"] - o$recovery,
  orderext.minus.ext = x$recovery[x$method == "order.ext"] - x$recovery[x$method == "none.ext"],
  lost.bic = n$recovery & !b$recovery, lost.order = n$recovery & !o$recovery)
f <- function(v) c(mean = mean(v), se = sd(v) / sqrt(length(v)))
ch <- do.call(data.frame, aggregate(d[3:11], d[c("N", "k")], f))
write.csv(ch, "results/paired.csv", row.names = FALSE)

# Times, one core, nothing else running
set.seed(27100)
tm <- do.call(rbind, lapply(c(6, 8, 10, 12), function(k) do.call(rbind, lapply(1:(if (k == 12) 50 else 200), function(r)
  cbind(rep = r, replicate_one(k, 1000))))))
tm$total <- tm$t.screen + tm$t.search; tm$method <- factor(tm$method, METHODS)
write.csv(tm, "results/times.csv", row.names = FALSE)
ts <- do.call(data.frame, aggregate(tm[c("t.screen", "total", "regressions")], tm[c("method", "k")], function(v) c(mean = mean(v), median = median(v), max = max(v))))
write.csv(ts, "results/times_summary.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
options(width = 200); print(s, digits = 3); print(ch, digits = 2); print(ts, digits = 3)
