# split_calib.R -- how different are the two half-sample graphs when the structure is constant?
source("scripts/bootlib.R")
X <- as.matrix(read.csv("../archive/data/macro_us.csv")); k <- ncol(X); nm <- colnames(X); p <- 3
tf <- gmsvar(X, p = p); m <- tf$svar; At <- adjmat(tf$parents, k); ut <- upper.tri(At)
halves <- function(Y) { f1 <- fit_window(window_matrix(scale(Y[1:99, ], scale = FALSE), p), k); f2 <- fit_window(window_matrix(scale(Y[100:202, ], scale = FALSE), p), k)
  A1 <- adjmat(f1$parents, k); A2 <- adjmat(f2$parents, k)
  c(diff_halves = sum(A1[ut] != A2[ut]), miss1 = sum(At[ut] & !A1[ut]), miss2 = sum(At[ut] & !A2[ut]), extra1 = sum(!At[ut] & A1[ut]), extra2 = sum(!At[ut] & A2[ut]),
    arrows1 = sum(f1$compelled & tf$compelled), arrows2 = sum(f2$compelled & tf$compelled), lag_diff = sum(sapply(1:k, function(i) length(setdiff(union(f1$parents[[i]][f1$parents[[i]] > k], f2$parents[[i]][f2$parents[[i]] > k]), intersect(f1$parents[[i]], f2$parents[[i]]))))) ) }
d <- halves(X); cat("data:\n"); print(d)
sim <- t(sapply(1:300, function(r) { set.seed(940000 + r); halves(simulate_svar(m, 202)) }))
write.csv(rbind(data.frame(src = "data", t(d)), data.frame(src = "sim", sim)), "results/split_calib.csv", row.names = FALSE)
