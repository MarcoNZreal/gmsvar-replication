# gmsvar::var_order vs vars::VARselect (lags 1..pmax; gmsvar also allows p=0)
suppressMessages({library(vars); library(gmsvar)})
cfg <- list(M1=c(3,500), R7=c(7,2000), K15=c(15,1000)); dis <- 0; tot <- 0; maxd <- 0
for (mn in names(cfg)) { k <- cfg[[mn]][1]; n <- cfg[[mn]][2]
  for (r in 1:10) { X <- matrix(scan(sprintf("tig/%s_n%d_r%d.txt", mn, n, r), quiet=TRUE), n, k, byrow=TRUE)
    a <- var_order(X, pmax=6); b <- VARselect(X, lag.max=6, type="const")
    sel <- c(AIC=a$AIC, BIC=a$BIC, HQ=a$HQ); ref <- b$selection[c("AIC(n)","SC(n)","HQ(n)")]
    dis <- dis + sum(sel != ref); tot <- tot + 3
    cr <- b$criteria[c(1,3,2), ]; mine <- t(a$table[2:7, c("AIC","BIC","HQ")])
    maxd <- max(maxd, max(abs((cr - cr[,1]) - (mine - mine[,1])))) } }
cat(sprintf("selections compared %d, disagreements %d, max criterion difference %.2e\n", tot, dis, maxd))
