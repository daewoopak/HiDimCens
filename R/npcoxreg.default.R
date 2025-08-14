npcoxreg.default <- function(l, r, x, trunc, standardize = TRUE, tol = 1e-3, n.iter = 200, covmat = TRUE, ...) {
  
  match.call()
  
  # Ensure 'l' and 'r' are numeric and validate their relationship
  l <- as.numeric(l)
  r <- as.numeric(r)
  if (any(r < l)) stop("'l' must be smaller than 'r'.")
  
  # Validate 'x' input
  x <- as.matrix(x)
  if (!is.numeric(x)) stop("'x' must be numeric.")
  if (!is.matrix(x)) x <- matrix(x, ncol = 1)
  names.x <- if (is.null(colnames(x))) paste("x", 1:ncol(x), sep = "") else colnames(x)
  
  # Handle optional 'trunc' (truncation time)
  if (missing(trunc)) {
    trunc <- NULL
    ind.trunc <- FALSE
    smallest.trunc <- 0
  } else {
    trunc <- as.numeric(trunc)
    if (!is.numeric(trunc)) stop("'trunc' must be a numeric vector.")
    if (any(l < trunc)) stop("'trunc' must be smaller than 'l'.")
    ind.trunc <- TRUE
    smallest.trunc <- min(trunc)
  }
  
  lr  <- cbind(l, r)
  arglist <- fun_arglist(l, r, x, trunc, standardize, tol, n.iter)
  arglist$xnames <- names.x
  standardize <- arglist$standardize
  atrue_mu <- arglist$true_mu
  atrue_sd <- arglist$true_sd
  arglist$X <- x
  trunc <- arglist$trunc
  u <- arglist$set[,2]
  z <- arglist$z
  p <- ncol(z)
  n <- nrow(z)  
  
  # initials
  old_b <- rep(0, p)
  
  old_lambda <- fun_lamprofile(rep(1, n), lr, u, trunc, tol, n.iter) 
  unpen_fit <- fun_EM(old_b, old_lambda, lr, u, z, trunc, rep(0, p), tol, n.iter)
  
  final_b <- as.numeric(unpen_fit$b)
  final_lambda <- unpen_fit$lambda
  
  if (standardize == TRUE) {
    final_b <- final_b/atrue_sd
    final_lambda <- final_lambda/exp(sum(final_b * atrue_mu))
  }
  
  if (covmat == TRUE) {
    cov <- fun_cov_parallel(final_b, final_lambda, theta = 0, var.h = 5, arglist)
    final_se <- as.numeric(sqrt(diag(cov)))
    pvalue <- 2 * (1 - pnorm(abs(final_b/final_se)))
  } else {
    cov <- rep(NA, ncol(arglist$z))
    final_se <- pvalue <- NULL
  }
  
  results <- list()
  results$xnames <- names.x
  results$b <- final_b
  results$se <- final_se
  results$cov <- cov
  results$pvalue <- pvalue
  results$lambda <- final_lambda
  results$NPMLE_set <- arglist$set
  
  class(results) <- "npcoxreg"
  
  results
  
}






