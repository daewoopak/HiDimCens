fun_covij <- function(x, b, lambda, h, arglist) {
  
  length_b <- length(b)
  l <- arglist$l
  r <- arglist$r
  lr  <- cbind(l, r)
  u <- arglist$set[,2]
  
  tol <- arglist$tol
  niter <- arglist$n.iter
  trunc <- arglist$trunc
  X <- arglist$X
  
  ej <- x[1]
  ek <- x[2]
  
  b_ej <- b + h*canon(ej, len = length_b)
  b_ek <- b + h*canon(ek, len = length_b)
  b_ej_ek <- b + h*canon(ek, len = length_b) + h*canon(ej, len = length_b)
  
  lr  <- cbind(l, r)
  
  pen_lik_b <- log_penlikelihood(exp(X %*% b), lambda, lr, u, trunc, tol, niter)
  
  if (ej == ek) {
    pen_lik_b_ek <- pen_lik_b_ej <- log_penlikelihood(exp(X %*% b_ej), lambda, lr, u, trunc, tol, niter)
  } else {
    pen_lik_b_ej <- log_penlikelihood(exp(X %*% b_ej), lambda, lr, u, trunc, tol, niter)
    pen_lik_b_ek <- log_penlikelihood(exp(X %*% b_ek), lambda, lr, u, trunc, tol, niter)
  }
  
  pen_lik_b_ej_ek <- log_penlikelihood(exp(X %*% b_ej_ek), lambda, lr, u, trunc, tol, niter)
  value <- - (pen_lik_b_ej_ek - pen_lik_b_ej - pen_lik_b_ek + pen_lik_b)/h^2
  
  return(c(ej, ek, value))
  
}
