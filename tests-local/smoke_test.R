# Run after installing the candidate. Fails rather than reporting invalid outputs.
library(bIbW)
set.seed(12345)
G <- 2000; n <- 600
mu <- rgamma(G,shape=2,rate=2)
X <- sapply(seq_len(n), function(j) rnbinom(G,size=0.1,mu=mu))
rownames(X) <- paste0("g_",seq_len(G)); colnames(X) <- paste0("c_",seq_len(n))
check <- function(group) {
  fit <- bIbWNoRm(X,Clusters=group,Method="KernSmooth",MF=FALSE)
  stopifnot(identical(dim(fit$NormalizedData),dim(X)),
            identical(dimnames(fit$NormalizedData),dimnames(X)),
            length(fit$ScaleFactors)==n,all(is.finite(fit$ScaleFactors)),
            all(fit$ScaleFactors>0),all(is.finite(fit$NormalizedData)),
            all((fit$NormalizedData==0)==(X==0)))
  fit
}
a <- check(rep(1,n)); b <- check(rep(1:2,each=n/2))
stopifnot(abs(median(b$ScaleFactors)-1)<1e-10)
cat("SMOKE TEST PASSED: single and multiple groups\n")
writeLines(capture.output(sessionInfo()))
