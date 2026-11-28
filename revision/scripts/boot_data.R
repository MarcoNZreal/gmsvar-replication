# boot_data.R -- macro data: package bootstrap (raw rows) against a window-row bootstrap, several block lengths
source("scripts/bootlib.R")
X <- as.matrix(read.csv("../archive/data/macro_us.csv")); k <- ncol(X); nm <- colnames(X)
f <- gmsvar(X, p = 3); idx <- which(f$compelled, arr.ind = TRUE); rows <- NULL
for (b in c(4, 8, 12, 20)) for (sch in c("raw", "win")) { set.seed(2026 + b); bt <- boot_freq(X, 3, 300, b, sch)
  for (q in seq_len(nrow(idx))) rows <- rbind(rows, data.frame(block = b, scheme = sch, from = nm[idx[q, 1]], to = nm[idx[q, 2]], adjacency = bt$adjacency[idx[q, 1], idx[q, 2]], arrow = bt$direction[idx[q, 1], idx[q, 2]], reversed = bt$direction[idx[q, 2], idx[q, 1]]))
  write.csv(rows, "results/boot_data.csv", row.names = FALSE); message("block ", b, " ", sch, " done") }
