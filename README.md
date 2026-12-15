# bIbW: PLS-based normalization of single-cell RNA-seq data

Research implementation for **Normalization of single-cell RNA-seq data using partial least squares and adaptive fuzzy weighting**.

## Overview

bIbW is an R package for single-cell RNA-seq normalization using partial least squares (PLS) and adaptive Gaussian fuzzy weighting. The method jointly models lower and upper midquantile confidence bounds to estimate cell-specific normalization factors, with reference-based adjustment across cell populations.

## Validation and Reproducibility

The repository provides source code, benchmark scripts, numerical results, and reproducibility instructions. Package installation, single-group and multiple-group normalization, and simulation plot generation from 300 saved replicates were validated using R 4.6.0 on Ubuntu 24.04.4 LTS.

## Installation and validation

From the repository root, with R and an Rcpp-compatible C++ toolchain:

```sh
Rscript reproducibility/scripts/install_dependencies.R
R CMD INSTALL .
Rscript tests-local/smoke_test.R
```

The dependency script installs currently compatible packages; it is not the original historical environment. If a dependency is unavailable, resolve its compatible version before running. Record `sessionInfo()` and generate a lockfile only in the tested environment.

## Usage

```r
library(bIbW)
set.seed(12345)
G <- 2000; n <- 600
mu <- rgamma(G, shape=2, rate=2)
X <- sapply(seq_len(n), function(j) rnbinom(G, size=0.1, mu=mu))
rownames(X) <- paste0("g_", seq_len(G))
colnames(X) <- paste0("c_", seq_len(n))
fit <- bIbWNoRm(X, Clusters=rep(1,n), Method="KernSmooth", MF=FALSE)
fit$NormalizedData
fit$ScaleFactors
```

For multiple groups, supply labels in cell order. Use named genes and cells, sufficient nonzero expression, and valid positive bandwidths and correlation multipliers. Legacy `Scaling` and `MF=TRUE` paths are not validated for the paper; use `Scaling=NULL, MF=FALSE`. See `?bIbWNoRm`.

## Reproduction

See [reproducibility/README.md](reproducibility/README.md) for original files, simulation mapping, real-data inputs, corrections, and remaining blockers.

## License

The candidate retains the GPL (>= 2) declaration in the current public DESCRIPTION. The previous repository README mentioned MIT; the maintainers should resolve that discrepancy before publishing. Third-party datasets and reference gene lists retain their original terms.
