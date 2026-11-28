# block_length.R -- block-length table of the Paper 1 supplement: gmsvar_boot() of version 0.5.0 on the macro fit, 2000 resamples per block length.
suppressPackageStartupMessages(library(gmsvar)); stopifnot(packageVersion("gmsvar") == "0.5.0")
M <- as.matrix(read.csv("../archive/data/macro_us.csv")); f <- gmsvar(M, p = 3); rows <- NULL
for (b in c(4, 8, 12, 20)) { e <- gmsvar_boot(f, M, B = 2000, block = b, seed = 2026)$edges; e$block <- b; rows <- rbind(rows, e) }
write.csv(rows, "results/block050_B2000.csv", row.names = FALSE)
