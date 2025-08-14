---
---
---

# HiDimCens

This package provides variable selection methods for the Cox model with interval-censored and possibly left-truncated data. It is designed for ultra-high dimensional settings where the number of covariates can grow exponentially with the sample size. The methods employ penalized nonparametric maximum likelihood estimation with popular penalty functions, including lasso, adaptive lasso, SCAD, and MCP. Notably, methods using adaptive lasso or folded concave penalties are proven to satisfy the oracle property, ensuring consistent variable selection even in high-dimensional settings (Pak et al.)

## Installation

``` r
install.packages("HiDimCens")
```

## Implementation

The main function in the package is the `hdcoxreg` function, which is designed for high-dimensional variable selection in interval-censored and left-truncated data. The key arguments in `hdcoxreg` include:

-   `l`: Left endpoint of the censoring interval.
-   `r`: Right endpoint of the censoring interval.
-   `x`: Covariates to be penalized.
-   `unpen.x`: Covariates that are included in the model without penalization.
-   `trunc`: Left truncation times. If `trunc` is missing, the data is assumed to be interval-censored only.
-   `penalty`: A character string specifying the penalty function used for variable selection. Options include:
    -   `"lasso"`: Least absolute shrinkage and selection operator (default).
    -   `"alasso"`: Adaptive lasso (requires `initial.b`).
    -   `"mcp"`: Minimax concave penalty (MCP).
    -   `"scad"`: Smoothly clipped absolute deviation (SCAD).

The package also includes the `npcoxreg` function, which provides nonparametric estimation for the Cox proportional hazards model.

## Example

The package includes the `simdat` dataset as an example. It contains interval-censored survival data with a sample size of 200, including two covariates—one binary and one continuous—along with 500 single nucleotide polymorphisms (SNPs).

``` r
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
```

## Reference

Pak et al. (2025+). "Variable Selection in Ultra-high Dimensional Feature Space for the Cox Model with Interval-Censored Data". Available at: <https://doi.org/10.48550/arXiv.2405.01275>.
