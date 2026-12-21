# Independent checks on the saved output. Run after screening_simulation.R.
d <- read.csv("results/replications.csv")
m <- read.csv("results/summary.csv")
tab <- read.csv("results/table2.csv")
stopifnot(nrow(d)==16000, nrow(m)==16, nrow(tab)==8)
for (i in seq_len(nrow(m))) {
  row <- m[i,]
  s <- subset(d,N==row$N & a==row$a & gap==row$gap)
  stopifnot(nrow(s)==1000, all(s$replicate==1:1000),
            max(abs(colMeans(s[,5:13])-unlist(row[4:12]))) < 1e-10)
  w <- subset(tab,a==row$a & gap==row$gap)
  cols <- if (row$N==2000) 3:5 else 6:8
  stopifnot(nrow(w)==1,all(w[1,cols]==unlist(row[c("none","fixed.recovery","bic.recovery")])))
}
# Recreate the first batch and use direct QR fits instead of covariance
# calculations. Build candidate graphs as pairs of explicit parent sets.
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(17591)
N <- 2000L
x <- matrix(rnorm(220000),2200,100)
y <- matrix(rnorm(220000),2200,100)
for (k in 3:2200) {
  x[k,] <- x[k,]+.1*(x[k-1,]+x[k-2,]+y[k-1,])
  y[k,] <- y[k,]+x[k,]+.1*y[k-1,]
}
for (j in 1:10) {
  i <- 201:2200
  z <- cbind(x=x[i,j],y=y[i,j],x1=x[i-1,j],y1=y[i-1,j],x2=x[i-2,j],y2=y[i-2,j])
  fitsets <- function(resp) {
    p <- setdiff(colnames(z),resp)
    sets <- c(list(character()),unlist(lapply(1:5,function(k) combn(p,k,simplify=FALSE)),recursive=FALSE))
    full <- lm(z[,resp] ~ .,data=as.data.frame(z[,p]))
    tval <- abs(coef(summary(full))[-1,3])
    do.call(rbind,lapply(sets,function(P) {
      e <- lm.fit(cbind(1,z[,P,drop=FALSE]),z[,resp])$residuals
      target <- if (resp=="x") c("x1","y1","x2") else c("x","y1")
      data.frame(score=N*log(mean(e^2))+length(P)*log(N), correct=setequal(P,target),
                 current=any(P %in% c("x","y")), weakest=min(c(Inf,tval[P])))
    }))
  }
  g <- merge(fitsets("x"),fitsets("y"),by=NULL)
  g <- subset(g,!(current.x & current.y))
  stopifnot(nrow(g)==768)
  for (rule in c("none","fixed","bic")) {
    cut <- switch(rule,none=-Inf,fixed=qt(.975,N-6),bic=sqrt(log(N)))
    h <- subset(g,pmin(weakest.x,weakest.y)>cut)
    correct <- h$correct.x & h$correct.y
    score <- h$score.x + h$score.y
    field <- if (rule=="none") rule else paste0(rule,".recovery")
    stopifnot(d[j,field]==as.integer(any(correct) && score[correct]<min(score[!correct])))
    if (rule!="none") stopifnot(d[j,paste0(rule,".all")]==any(correct),
                                d[j,paste0(rule,".candidates")]==nrow(h))
  }
}
message("All summaries, Table 2 and 10 independent QR comparisons passed.")
