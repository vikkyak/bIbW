\name{bIbWNoRm}
\alias{bIbWNoRm}
\title{Historical PLS-based single-cell normalization}
\usage{
bIbWNoRm(Data, Clusters = NULL, Scaling = NULL,
    FilterExpression = 0, FilterCellNum = 10,
    Method = c("KernSmooth", "SJ", "ucv", "bcv", "nrd"),
    Thresh = 1.5, MF = FALSE, BPPARAM = BiocParallel::SerialParam())
}
\arguments{
  \item{Data}{Nonnegative genes-by-cells count matrix with unique gene and cell names.}
  \item{Clusters}{Cell group labels; NULL treats all cells as one group.}
  \item{Scaling}{Legacy argument; leave NULL for the paper configuration.}
  \item{FilterExpression}{Minimum median nonzero expression.}
  \item{FilterCellNum}{Minimum number of expressing cells per retained gene.}
  \item{Method}{Bandwidth selector. The paper uses KernSmooth.}
  \item{Thresh}{Positive Gaussian distance cutoff.}
  \item{MF}{Legacy optional singular-value adjustment. FALSE for the paper benchmarks with available scripts.}
  \item{BPPARAM}{BiocParallel backend for group processing. Serial recommended for initial validation.}
}
\description{Uses paired PLS scores of lower and upper midquantile confidence bounds, gene-specific kernel weights, and the sum of separately median-centered factors.}
\details{Requires enough detected genes per group and cell, valid PLS components, finite positive bandwidths and, when grouped, a positive finite average correlation. The historical algorithm is retained; degenerate inputs are not guaranteed to work.}
\value{A list with NormalizedData and ScaleFactors.}
