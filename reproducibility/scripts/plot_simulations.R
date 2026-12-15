# Run from repository root. Plots the 50 original observations per method.
input <- "reproducibility/results_original"
output <- "reproducibility/output/plots_from_saved_results"
dir.create(output, recursive=TRUE, showWarnings=FALSE)
methods <- c("Naive","scL","scran","SCT","Psi","Pro")
labels <- c("RC","scKWARN","scran","sctransform","PsiNorm","Pro")
metrics <- c(F1="F1 score",Sen="Sensitivity",Spe="Specificity",bias="Log2 fold-change bias")
for (scenario in c("LibSize","RNA","Drop")) {
  a <- read.delim(file.path(input,paste0(scenario,"_fc_matrixS11_1_0.05.csv")))
  b <- read.delim(file.path(input,paste0(scenario,"_fc_matrixS111_1_0.05.csv")))
  stopifnot(nrow(a)==50,nrow(b)==50,ncol(a)==30,ncol(b)==30,
            all(is.finite(as.matrix(a))),all(is.finite(as.matrix(b))))
  png(file.path(output,paste0(scenario,"_corrected.png")), width=3200,height=2100,res=250)
  par(mfrow=c(2,4),mar=c(7,4,3,1))
  for (metric in names(metrics)) {
    cols <- paste(methods,metric,sep="_")
    lim <- range(unlist(a[cols]),unlist(b[cols]))
    for (j in 1:2) {
      d <- list(a,b)[[j]]
      boxplot(d[cols],names=labels,las=2,ylim=lim,ylab=metrics[[metric]],
              main=paste(metrics[[metric]],c("SIM-I","SIM-II")[j],sep=" / "))
      if (metric=="bias") abline(h=0,lty=2)
    }
  }
  dev.off()
}
