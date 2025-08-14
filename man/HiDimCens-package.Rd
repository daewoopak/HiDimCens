\name{HiDimCens-package}
\alias{HiDimCens-package}
\alias{HiDimCens}
\docType{package}
\title{
  High-Dimensional Feature Selection for Interval-Censored Data
}
\description{
  The HiDimCens package provides variable selection methods for interval-censored and possibly left-truncated survival data in an ultra-high dimensional setting.
}
\details{
  This package performs variable selection using a penalized nonparametric maximum likelihood estimation approach with popular penalty functions, including lasso, adaptive lasso, SCAD, and MCP.
  It ensures the oracle property for adaptive lasso, SCAD, and MCP. The detailed description can be found in Pak et al. (2025+).
}

\references{
Pak et al. (2025+). "Variable Selection in Ultra-high Dimensional Feature Space for the Cox Model with Interval-Censored Data".
Available at: https://doi.org/10.48550/arXiv.2405.01275.
}
\keyword{ package }
\seealso{
  \code{\link{hdcoxreg}}
}
\examples{
  \dontrun{
    data(simdat)

    # Extract left and right endpoints of the censoring interval
    l <- simdat$l
    r <- simdat$r

    # Define penalized and unpenalized covariates
    x <- simdat[, -c(1:4)]   # SNPs to be penalized
    unpen.x <- simdat[, c(3:4)] # Unpenalized covariates (binary & continuous)

    # Fit Cox model with different penalties
    res_lasso <- hdcoxreg(l, r, x, unpen.x, penalty = "lasso") 
    res_scad <- hdcoxreg(l, r, x, unpen.x, penalty = "scad") 
    res_mcp <- hdcoxreg(l, r, x, unpen.x, penalty = "mcp") 

    # Print results
    print(res_lasso)
    print(res_scad)
    print(res_mcp)
  }
}