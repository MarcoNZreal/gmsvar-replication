suppressMessages(library(BiDAG)); data(DBNdata); data(DBNmat); cat("data", dim(DBNdata), " truth", dim(DBNmat), "\n"); print(head(colnames(DBNdata), 18)); print(colnames(DBNmat))
sp <- scoreparameters("bge", DBNdata, DBN = TRUE, dbnpar = list(samestruct = TRUE, slices = 5, b = 3)); set.seed(1)
t0 <- proc.time()[3]; fit <- iterativeMCMC(sp, verbose = FALSE); cat("secs", proc.time()[3] - t0, " class", class(fit), "\n"); A <- as.matrix(getDAG(fit)); cat("dim est", dim(A), "\n")
T <- as.matrix(DBNmat); tr <- 16:27; cat("transition block (cols 16:27): true edges", sum(T[, tr]), " est", sum(A[, tr]), " both", sum(T[, tr] & A[, tr]), "\n"); cat("truth: edges into initial-slice cols from later rows:", sum(T[16:27, 1:15]), " est:", sum(A[16:27, 1:15]), "\n")
