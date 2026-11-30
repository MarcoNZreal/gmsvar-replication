# macro_witness.R -- explicit reversing DAGs for the lag-dependent arrows of the macro fit, after the minimal lag additions
suppressPackageStartupMessages(library(gmsvar)); M <- as.matrix(read.csv("../archive/data/macro_us.csv"))
f <- gmsvar(M, p = 3); k <- 6; m <- 24; par <- f$parents; nm <- colnames(M); ix <- function(s) match(s, nm)
lagp <- function(q, i) q[[i]][q[[i]] > k]
lab <- function(v) if (v <= k) nm[v] else sprintf("%s(t-%d)", nm[(v - 1) %% k + 1], (v - 1) %/% k)
acyc <- function(q) { A <- matrix(FALSE, k, k); for (i in 1:k) A[q[[i]][q[[i]] <= k], i] <- TRUE; left <- 1:k
  repeat { src <- left[colSums(A[left, left, drop = FALSE]) == 0]; if (!length(src)) return(length(left) == 0); left <- setdiff(left, src); if (!length(left)) return(TRUE) } }
equiv <- function(q1, q2) { D1 <- gmsvar:::.augmented(q1, k, m); D2 <- gmsvar:::.augmented(q2, k, m)
  all((D1 | t(D1)) == (D2 | t(D2))) && setequal(gmsvar:::.vstructs(D1), gmsvar:::.vstructs(D2)) }
rev1 <- function(q, j, i) { q[[i]] <- setdiff(q[[i]], j); q[[j]] <- c(q[[j]], i); q }
equalise <- function(q, nodes) { S <- unique(unlist(lapply(nodes, function(i) lagp(q, i)))); added <- c()
  for (i in nodes) { z <- setdiff(S, lagp(q, i)); q[[i]] <- c(q[[i]], z); added <- c(added, sprintf("%s -> %s", sapply(z, lab), nm[i])) }; list(q = q, added = added) }
U <- ix("dunemp"); T <- ix("dtbill"); I <- ix("infl")
cat("contemporaneous parents:\n"); for (i in 1:k) cat(nm[i], "<-", paste(nm[par[[i]][par[[i]] <= k]], collapse = ", "), "\n")
for (tgt in c("cons", "inv", "dtbill")) { j <- ix(tgt); e <- equalise(par, c(U, j)); w <- rev1(e$q, U, j)
  cat(sprintf("\nU -> %s: %d additions [%s]; reversed DAG acyclic %s, equivalent %s\n", tgt, length(e$added), paste(e$added, collapse = "; "), acyc(w), equiv(e$q, w))) }
e <- equalise(par, c(U, T, I)); w <- rev1(rev1(e$q, T, I), U, T)
cat(sprintf("\nT -> I: %d additions; reversing T->I and U->T: acyclic %s, equivalent %s\n", length(e$added), acyc(w), equiv(e$q, w)))
w1 <- rev1(e$q, T, I); cat(sprintf("reversing T->I alone: acyclic %s, equivalent %s\n", acyc(w1), equiv(e$q, w1)))
cat("added:", paste(e$added, collapse = "; "), "\n")
