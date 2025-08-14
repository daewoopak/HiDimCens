\name{simdat}
\alias{simdat}
\docType{data}
\title{Simulated High-Dimensional Interval-Censored Data}
\description{
\code{simdat} is a simulated data set designed to demonstrate the functionality of this package. 
It consists of interval-censored survival data with \eqn{n = 200}, including two covariates: one binary and one continuous, 
along with 500 single nucleotide polymorphisms (SNPs).
}
\usage{data("simdat")}
\format{
  A data frame with 3500 observations on the following variables:
  \describe{
    \item{\code{l}}{Left endpoint of the censoring interval.}
    \item{\code{r}}{Right endpoint of the censoring interval.}
    \item{\code{covariate1}}{Binary covariate.}
    \item{\code{covariate2}}{Continuous covariate.}
\item{\code{SNP1} to \code{SNP500}}{Simulated SNPs.}
  }
}
\seealso{\code{\link{hdcoxreg}}, \code{\link{npcoxreg}}}
\keyword{datasets}
