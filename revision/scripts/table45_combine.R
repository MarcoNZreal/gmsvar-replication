# table45_combine.R -- combine the per-fit files of table4_050.R and table5_gamma.R into the result files behind Tables 4 and 5 of Paper 1.
rd <- function(d) do.call(rbind, lapply(list.files(d, full.names = TRUE), read.csv))
r3 <- rd("results/t4/r3"); r3$tot <- r3$cc_err + r3$cl_err; write.csv(r3, "results/table4_050_r3.csv", row.names = FALSE)
write.csv(rd("results/t4/r0"), "results/table4_050_r0.csv", row.names = FALSE)
g <- rd("results/t5/r3"); b <- r3[r3$variant %in% c("BIC", "EBIC.5"), names(g)]; x <- rbind(g, b); x$tot <- x$cc_err + x$cl_err
x$variant <- factor(x$variant, c("BIC", "G025", "EBIC.5", "G075", "G1")); write.csv(x, "results/table5_gamma_r3.csv", row.names = FALSE)
print(reshape(aggregate(tot ~ variant + n + fam, x, mean), idvar = c("fam", "n"), timevar = "variant", direction = "wide"), digits = 3, row.names = FALSE)
