# Tables 3 and 4 and the a = 0.10 results of the paper.
# Run from this folder: Rscript --vanilla simulations.R
# Each setting has its own seed, so settings can be rerun separately and the
# number of cores does not affect the results.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
source("functions.R")
dir.create("results", showWarnings = FALSE)

t3 <- expand.grid(d = c(-1, 0, 1), N = c(10000, 100000), k = 2:3)
t3$gap <- mapply(gap_for, t3$k, 0.2, t3$N, t3$d)
t3 <- data.frame(table = "3", k = t3$k, a = 0.2, gap = t3$gap, N = t3$N, d = t3$d,
                 R = ifelse(t3$N == 10000, 10000, 4000))
t4 <- expand.grid(gap = c(0, .03, .06, .09), N = c(2000, 10000), k = 2:3)
t4 <- data.frame(table = "4", k = t4$k, a = 0.15, gap = t4$gap, N = t4$N, d = NA, R = 10000)
w <- data.frame(table = "weak", k = 2, a = 0.10, gap = c(0, .03, .06, .09),
                N = 2000, d = NA, R = 10000)
jobs <- rbind(t3, t4, w)
jobs$seed <- 17591 + seq_len(nrow(jobs))

one <- function(i) with(jobs[i, ], {
  set.seed(seed)
  run_cell(k, a, gap, N, R, batch = if (N > 10000) 50 else 200)
})
cores <- if (.Platform$OS.type == "windows") 1L else max(1L, parallel::detectCores())
res <- parallel::mclapply(seq_len(nrow(jobs)), one, mc.cores = cores,
                          mc.preschedule = FALSE)
stopifnot(!vapply(res, inherits, TRUE, "try-error"))
out <- cbind(jobs[c("table", "d", "seed")], do.call(rbind, res))
write.csv(out, "results/simulations.csv", row.names = FALSE)

x <- out[out$table == "3", ]
tab3 <- data.frame(d = c(-1, 0, 1), Phi = pnorm(c(-1, 0, 1)),
                   matrix(x$bic, 3, dimnames = list(NULL,
                     c("two.10000", "two.100000", "three.10000", "three.100000"))))
write.csv(tab3, "results/table3.csv", row.names = FALSE)
x <- out[out$table == "4", ]
s <- x$N == 2000
tab4 <- data.frame(x[s, c("series", "gap")], x[s, c("none", "bic", "order")],
                   x[!s, c("none", "bic", "order")])
names(tab4)[3:8] <- paste0(c("none", "bic", "order"), rep(c(".2000", ".10000"), each = 3))
write.csv(tab4, "results/table4.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
print(round(tab3, 3)); print(tab4, digits = 3); print(out[out$table == "weak", ], digits = 3)
