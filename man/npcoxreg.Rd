\name{npcoxreg}
\alias{npcoxreg}
\alias{npcoxreg.default}
\alias{print.npcoxreg}
\title{Performing nonparametric estimation for the Cox proportional hazards model with interval-censored data}
\usage{
\method{npcoxreg}{default}(
  l,
  r,
  x,
  trunc,
  standardize = TRUE,
  tol = 0.001,
  n.iter = 200,
  covmat = TRUE,
  ...
)
}
\arguments{
\item{l}{Numeric vector. Left endpoint of the censoring interval.}

\item{r}{Numeric vector. Right endpoint of the censoring interval. If right-censored, set to \code{Inf}.}

\item{x}{Numeric matrix. Covariates for estimation. The number of covariates must be smaller than the sample size.}

\item{trunc}{Numeric vector (optional). Left truncation times. If supplied, the estimation accounts for left truncation.
If \code{trunc} is missing, the data is assumed to be interval-censored only.}

\item{standardize}{Logical. Whether to standardize covariates before fitting. Defaults to \code{TRUE}.}

\item{tol}{Numeric. Convergence tolerance for estimation. Defaults to \code{1e-3}.}

\item{n.iter}{Integer. Maximum number of iterations for estimation. Defaults to \code{200}.}

\item{covmat}{Logical. Whether to compute the covariance matrix of the estimated coefficients. Defaults to \code{TRUE}.}

\item{...}{Additional arguments (currently ignored).}
}
\value{
An object of class \code{"npcoxreg"}, which includes:
\item{xnames}{Names of the covariates.}
\item{b}{Estimated regression coefficients.}
\item{se}{Standard errors of the estimated coefficients (returned if \code{covmat = TRUE}).}
\item{cov}{Covariance matrix of the estimated coefficients (returned if \code{covmat = TRUE}).}
\item{pvalue}{P-values for the estimated coefficients (returned if \code{covmat = TRUE}).}
\item{lambda}{Estimated values of the baseline hazard function at the set of maximal intersections.}
\item{NPMLE_set}{Set of maximal intersections used for nonparametric baseline hazard estimation.}
}
\description{
Implements nonparametric estimation for the Cox proportional hazards model with interval-censored and
possibly left-truncated data. This function does not perform variable selection
and is applicable in settings where the number of covariates is smaller than the sample size (\eqn{n > p}).
}
\details{
The function estimates the regression coefficients and the baseline hazard function
using a nonparametric maximum likelihood estimation (NPMLE) approach. Since this method does not incorporate penalization, it requires the number of observations
to be larger than the number of covariates (\eqn{n > p}).

When \code{standardize = TRUE}, covariates are standardized during estimation. However, the output coefficients of this function are
transformed back to the original scale to ensure interpretability.

The detailed estimaion procedures can be found in Pak et al. (2025+).
}
\examples{
data(simdat)

# Extract left and right endpoints of the censoring interval
l <- simdat$l
r <- simdat$r

# Define unpenalized covariates (binary & continuous)
unpen.x <- simdat[, c(3:4)]

res_np <- npcoxreg(l, r, unpen.x, covmat = TRUE)
res_np$cov  # Display covariance matrix
}
\references{
Pak et al. (2025+). "Variable Selection in Ultra-high Dimensional Feature Space for the Cox Model with Interval-Censored Data".
Available at: https://doi.org/10.48550/arXiv.2405.01275.
}
