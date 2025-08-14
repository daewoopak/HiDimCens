\name{hdcoxreg}
\alias{hdcoxreg}
\alias{hdcoxreg.default}
\alias{print.hdcoxreg}
\title{Performing high-dimensional variable selection for interval-censored data}
\usage{
\method{hdcoxreg}{default}(
  l,
  r,
  x,
  unpen.x = NULL,
  trunc,
  penalty = "lasso",
  initial.b = NULL,
  standardize = TRUE,
  tol = 0.01,
  n.iter = 100,
  n.theta = 100,
  threshold = NULL,
  save.time = TRUE,
  ...
)
}
\arguments{
\item{l}{Numeric vector. Left endpoint of the censoring interval.}

\item{r}{Numeric vector. Right endpoint of the censoring interval. If right-censored,
set to \code{Inf}.}

\item{x}{Numeric matrix. Covariates to be penalized. The number of covariates
can exceed the sample size.}

\item{unpen.x}{Numeric matrix (Optional). Covariates that are not penalized.}

\item{trunc}{Numeric vector (If provided). Left truncation times. If supplied,
the function performs variable selection for interval-censored and left-truncated data.
If \code{trunc} is missing, the data is assumed to be interval-censored only.}

\item{penalty}{Character string. Type of penalty function used for variable selection.
Options are \code{"lasso"}, \code{"alasso"}, \code{"mcp"}, and \code{"scad"}. Defaults to \code{"lasso"}.}

\item{initial.b}{Numeric vector. Initial coefficient estimates for adaptive lasso.
Required when \code{penalty = "alasso"}.}

\item{standardize}{Logical. Whether to standardize covariates before fitting.
Defaults to \code{TRUE}.}

\item{tol}{Numeric. Convergence tolerance for optimization. Defaults to \code{1e-2}.}

\item{n.iter}{Integer. Maximum number of iterations for model fitting. Defaults to \code{100}.}

\item{n.theta}{Integer. Number of threshing parameter values to consider. Defaults to \code{100}.}

\item{threshold}{Numeric vector (Optional). Custom threshold values for tuning parameter selection.
If specified, \code{n.theta} is automatically set to the length of \code{threshold}. Defaults to \code{NULL}.}

\item{save.time}{Logical. Whether to use computational shortcuts for efficiency.
Defaults to \code{TRUE}.}

\item{...}{Additional arguments (currently ignored).}
}
\value{
An object of class \code{"hdcoxreg"}, which includes:
\item{xnames}{Names of the covariates.}
\item{penalty}{The penalty function used in model fitting.}
\item{b}{Estimated regression coefficients.}
\item{lambda}{Estimated values of the baseline hazard function at the set of maximal intersections.}
\item{theta}{Sequence of theta values considered.}
\item{gic}{Generalized information criterion values.}
\item{n.theta}{Number of values used for the thresholding parameter.}
\item{NPMLE_set}{Set of maximal intersections used for nonparametric baseline hazard estimation.}
\item{initial.b}{Initial coefficient estimates (if provided).}
\item{standardize}{Indicates whether standardization was applied.}
\item{p.penalized}{Number of penalized covariates.}
\item{p.nonpenalized}{Number of unpenalized covariates.}
\item{ind.trunc}{Indicates whether left truncation was applied.}
}
\description{
Implements penalized variable selection methods for the cox proportional hazards
model with interval-censored and possibly left-truncated data in an ultra-high dimensional setting (\eqn{n < p}).
Variable selection is performed using penalized nonparametric maximum likelihood estimation,
incorporating popular penalties such as lasso, adaptive lasso, SCAD, and MCP.
}
\details{
The number of thresholding values is determined by \code{n.theta}, which defaults to 100. The sequence of \eqn{\theta} values is defined as
\eqn{\theta_r = \theta_{\max} (\theta_{\min}/\theta_{\max})^{(r-1)/n.theta}}, where \eqn{r = 1, \dots, n.theta}, ensuring a smooth and
logarithmically spaced transition across the range. The maximum threshold value, \eqn{\theta_{\max}}, is chosen to be sufficiently large
to ensure that all estimated coefficients \eqn{\hat{\beta}_j} are zero. The minimum threshold value, \eqn{\theta_{\min}}, is typically set to
\eqn{0.05 \times \theta_{\max}} for most penalties and \eqn{0.0001 \times \theta_{\max}} for adaptive lasso. The detailed description can be found in Pak et al. (2025+).

When \code{standardize = TRUE}, covariates are standardized during estimation. However, the output coefficients of this function are
transformed back to the original scale to ensure interpretability.
}
\examples{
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
\references{
Pak et al. (2025+). "Variable Selection in Ultra-high Dimensional Feature Space for the Cox Model with Interval-Censored Data".
Available at: https://doi.org/10.48550/arXiv.2405.01275.
}
