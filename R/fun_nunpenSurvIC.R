unpenSurvIC <- function(lowerIC, upperIC, X, trunc, normalize.X, 
                              tol = 1e-3, niter = 200, covmat = TRUE, ...) {
  
  match.call()
  
  if(missing(trunc)) {
    trunc <- NULL
    ind.trunc <- FALSE
    smallest.trunc <- 0
  } else {
    ind.trunc <- TRUE
    smallest.trunc <- min(trunc)
  }
  
  xnames <- colnames(X)
  arglist <- fun_arglist(lowerIC, upperIC, X, trunc, normalize.X, tol, niter)
  arglist$xnames <- xnames
  normalize <- arglist$normalize
  atrue_mu <- arglist$true_mu
  atrue_sd <- arglist$true_sd
  
  l <- arglist$l
  r <- arglist$r
  lr  <- cbind(l, r)
  u <- arglist$set[,2]
  z <- arglist$z
  p <- ncol(z)
  n <- nrow(z)  
  tol <- arglist$tol
  niter <- arglist$niter
  trunc <- arglist$trunc
  xnames <- arglist$xnames
  
  arglist$X <- X
  
  # initials
  old_b <- rep(0, p)
  old_lambda <- fun_lamprofile(rep(1, n), lr, u, trunc, tol, niter) 
  unpen_fit <- fun_EM(old_b, old_lambda, lr, u, z, trunc, rep(0, p), tol, niter)

  final_b <- as.numeric(unpen_fit$b)
  final_lambda <- unpen_fit$lambda

  if (normalize == TRUE) {
    final_b <- final_b/atrue_sd
    final_lambda <- final_lambda/exp(sum(final_b * atrue_mu))
  }

  if (covmat == TRUE) {
    message(" Now: calculating the covariance matrix")
    cov <- fun_cov_parallel(final_b, final_lambda, theta = 0, var.h = 5, arglist)
  } else {
    cov <- rep(NA, ncol(arglist$z))
  }

  final_se <- as.numeric(sqrt(diag(cov)))
  pvalue <- 2 * (1 - pnorm(abs(final_b/final_se)))
  
  
  results <- list()
  results$b <- final_b
  results$se <- final_se
  results$cov <- cov
  results$pvalue <- pvalue
  results$lambda <- final_lambda
  results$NPMLE_set <- arglist$set
  results$distance <- unpen_fit$distance
  results$iters <- unpen_fit$iter
  
  return(results)
  
}

