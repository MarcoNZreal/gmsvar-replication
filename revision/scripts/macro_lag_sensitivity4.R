suppressPackageStartupMessages(library(gmsvar)); M <- as.matrix(read.csv("../archive/data/macro_us.csv"))
f <- gmsvar(M, p = 3); k <- 6; m <- 24; par <- f$parents; nm <- colnames(M); ix <- function(s) match(s, nm)
lab <- function(v) if (v <= k) nm[v] else sprintf("%s(t-%d)", nm[(v - 1) %% k + 1], (v - 1) %/% k)
lagp <- function(i) par[[i]][par[[i]] > k]
need <- function(a, b) rbind(if (length(setdiff(lagp(b), lagp(a)))) cbind(a, setdiff(lagp(b), lagp(a))), if (length(setdiff(lagp(a), lagp(b)))) cbind(b, setdiff(lagp(a), lagp(b))))
T <- ix("dtbill"); I <- ix("infl"); U <- ix("dunemp")
# links among dunemp, dtbill, infl: make the lag sets of all three equal (union of their lagged parents)
S <- unique(c(lagp(T), lagp(I), lagp(U))); adds <- do.call(rbind, lapply(c(T, I, U), function(i) { z <- setdiff(S, lagp(i)); if (length(z)) cbind(i, z) }))
comp <- function(rows) { q <- par; for (j in rows) q[[adds[j, 1]]] <- c(q[[adds[j, 1]]], adds[j, 2]); d <- gmsvar:::cpdag_cc(q, k, m); c(TI = d[T, I] | d[I, T], UT = d[U, T] | d[T, U], UC = d[U, ix("cons")], UI = d[U, ix("inv")]) }
cat("additions:", nrow(adds), "\n"); print(apply(adds, 1, function(z) paste(lab(z[2]), "->", nm[z[1]]))); print(comp(seq_len(nrow(adds))))
keep <- seq_len(nrow(adds)); repeat { drop <- NA; for (j in keep) if (!comp(setdiff(keep, j))[["TI"]]) { drop <- j; break }; if (is.na(drop)) break; keep <- setdiff(keep, drop) }
cat("irreducible set for dtbill -> infl:", length(keep), "\n"); print(apply(adds[keep, , drop = FALSE], 1, function(z) paste(lab(z[2]), "->", nm[z[1]])))
# exhaustive check that no set of size < length(keep) from the 16 works
small <- FALSE; for (s in 1:(length(keep) - 1)) { cb <- combn(nrow(adds), s); for (j in seq_len(ncol(cb))) if (!comp(cb[, j])[["TI"]]) { small <- TRUE; cat("smaller set found, size", s, "\n"); break }; if (small) break }
if (!small) cat("no smaller subset of the 16 works\n")
