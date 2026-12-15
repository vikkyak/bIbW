# Installs current compatible packages, NOT a recovered historical environment.
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
core <- c("Rcpp","Matrix","BiocParallel","dynutils","mixOmics","Qtools","KernSmooth")
bench <- c("SCnorm","scran","sctransform","scKWARN","MAST","PsiNorm","scone","edgeR","DESeq2","scater","limma","SingleCellExperiment","SummarizedExperiment","umap","scales")
BiocManager::install(unique(c(core,bench)),ask=FALSE,update=FALSE)
