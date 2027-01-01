# Section 6: the data example repeated with the extended BIC in the search.
# The screens keep the cutoff sqrt(log N). "extended = 0" repeats us_macro.R.
# Run from this folder: Rscript --vanilla us_macro_extended.R
d <- read.csv("data/us_macro_quarterly.csv")
growth <- c("realgdp", "realcons", "realinv", "realgovt", "realdpi", "cpi", "m1")
S <- cbind(sapply(d[growth], function(v) 100 * diff(log(v))),
           sapply(d[c("tbilrate", "unemp")], diff))

rss <- function(W, y, x) sum(lm.fit(cbind(1, W[, x, drop = FALSE]), W[, y])$residuals^2)
tstat <- function(W, y, x) {
  s <- summary(lm(W[, y] ~ W[, x]))$coefficients[-1, , drop = FALSE]
  setNames(s[, "t value"], colnames(W)[x])
}
link <- function(u, v) paste(u, v, sep = " - ")

analyse <- function(x, y, p) {
  n <- length(x)
  W <- cbind(X = x[(p + 1):n], Y = y[(p + 1):n])
  for (l in 1:p) {
    W <- cbind(W, x[(p + 1 - l):(n - l)], y[(p + 1 - l):(n - l)])
    colnames(W)[2 * l + 1:2] <- paste0(c("X", "Y"), l)
  }
  N <- nrow(W); lags <- 3:ncol(W); cut <- sqrt(log(N)); nm <- colnames(W)
  kept <- function(y, x) {
    j <- x[abs(tstat(W, y, x)) > cut]
    ifelse(j <= 2, "X - Y", link(nm[y], nm[j]))
  }
  cig <- unique(unlist(c(kept(1, c(2, lags)), kept(2, c(1, lags)))))
  aware <- unique(unlist(c(cig, kept(1, lags), kept(2, lags))))
  sets <- lapply(0:(2^(2 * p) - 1), function(m) lags[bitwAnd(m, 2^(seq_along(lags) - 1)) > 0])
  # all parent sets, with or without the other current variable
  score <- function(y, other) {
    P <- if (other) lapply(sets, function(s) c(3 - y, s)) else sets
    lab <- lapply(P, function(s) c(if (other) "X - Y",
                  if (length(s) > other) link(nm[y], nm[s[s > 2]])))
    list(bic = vapply(P, function(s) N * log(rss(W, y, s) / N) + length(s) * PEN(N, ncol(W)), 0), lab = lab)
  }
  A <- list(score(1, FALSE), score(1, TRUE)); B <- list(score(2, FALSE), score(2, TRUE))
  search <- function(allow) {
    pick <- function(z) {
      ok <- vapply(z$lab, function(l) is.null(allow) || all(l %in% allow), TRUE)
      if (!any(ok)) return(list(bic = Inf))
      i <- which(ok)[which.min(z$bic[ok])]
      list(bic = z$bic[i], lab = z$lab[[i]])
    }
    a <- lapply(A, pick); b <- lapply(B, pick)
    u <- list(c(a[[1]]$bic + b[[1]]$bic), a[[1]]$bic + b[[2]]$bic, a[[2]]$bic + b[[1]]$bic)
    i <- which.min(unlist(u))
    list(bic = u[[i]], links = c(a[[c(1, 1, 2)[i]]]$lab, b[[c(1, 2, 1)[i]]]$lab))
  }
  U <- search(NULL); C <- search(cig); O <- search(aware)
  list(N = N, W = W, selected = U$links, cig.links = C$links, order.links = O$links,
       cig.lost = setdiff(U$links, cig), order.lost = setdiff(U$links, aware),
       cig.increase = C$bic - U$bic, order.increase = O$bic - U$bic)
}

pairs <- combn(colnames(S), 2)
out <- NULL
for (extended in 0:1) {
  PEN <- function(N, q) log(N) + extended * log(q - 1)     # penalty per link
  out <- rbind(out, do.call(rbind, lapply(1:4, function(p) do.call(rbind, lapply(seq_len(ncol(pairs)), function(i) {
    r <- analyse(S[, pairs[1, i]], S[, pairs[2, i]], p)
    data.frame(extended = extended, lags = p, N = r$N, X = pairs[1, i], Y = pairs[2, i],
               selected = paste(r$selected, collapse = "; "),
               lost.BIC.screen = paste(r$cig.lost, collapse = "; "),
               lost.order.aware = paste(r$order.lost, collapse = "; "),
               increase.BIC.screen = round(r$cig.increase, 4),
               increase.order.aware = round(r$order.increase, 4))
  })))))
}
write.csv(out, "results/us_macro_extended.csv", row.names = FALSE)
print(aggregate(cbind(BIC.screen = lost.BIC.screen != "", order.aware = lost.order.aware != "") ~ lags + extended, out, sum))
print(subset(out, X == "realgdp" & Y == "realinv", -c(X, Y)), row.names = FALSE)
