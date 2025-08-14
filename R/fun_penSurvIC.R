fun_penSurvIC <- function(penalty, arglist, tilde_b, n.theta, threshold, save.time) {
  
  l <- arglist$l
  r <- arglist$r
  lr  <- cbind(l, r)
  u <- arglist$set[,2]
  z <- arglist$z
  p <- ncol(z)
  n <- nrow(z)  
  tol <- arglist$tol
  niter <- arglist$n.iter
  trunc <- arglist$trunc
  n_pen <- arglist$n_pen
  n_nonpen <- arglist$n_nonpen
  xnames <- arglist$xnames
  standardize <- arglist$standardize
  atrue_mu <- arglist$true_mu
  atrue_sd <- arglist$true_sd
  
  # calculate unpenalized MLE for nonpen_X
  old_b <- rep(0, n_pen)
  old_lambda <- fun_lamprofile(rep(1, n), lr, u, trunc, tol, niter) 
  if (n_nonpen != 0) {
    z_nonpen <- as.matrix(z[,n_pen + 1:n_nonpen])
    fit_EM0 <- try(fun_EM(rep(0, n_nonpen), old_lambda, lr, u, z_nonpen, trunc, rep(0, n_nonpen), tol, niter), silent = TRUE)
    old_b <- c(old_b, fit_EM0$b)
  }

  # calulate the maximum possible lambda
  expzb0 <- exp(z %*% old_b)
  old_lambda <- fun_lamprofile(expzb0, lr, u, trunc, tol, niter)

  if (is.null(threshold)) {
    list_yv <- fun_yv(old_b, old_lambda, lr, u, z, trunc)
    yj <- list_yv$y  
    vj <- list_yv$v
  
    # parameters for SCAD and MCP
    a <- 2.5
    gamma <- 1.5
  
    max_theta <- switch(penalty,
                        "lasso" = max(abs(yj)),
                        "alasso" = max(abs(yj) * abs(tilde_b)),
                        "scad" = max(max(abs(yj)), max(abs(yj) / abs(vj))),
                        "mcp" = max(max(abs(yj)), max(abs(yj) / abs(vj * gamma))))
    
    # make a set of 100 candidates
    e <- ifelse(penalty %in% c("alasso"), 1e-4, 0.05) # was e <- 0.05
    upper_theta <- max_theta
    lower_theta <- e * upper_theta
    set_theta <- upper_theta*(lower_theta/upper_theta)^((0:n.theta)/n.theta) # was 100
    set_theta <- unique(c(max_theta, set_theta, lower_theta))
  } else {
    set_theta <- threshold
  }
  
  len_theta <- length(set_theta)
  
  fit_b_set <- matrix(NA, nrow = len_theta, ncol = p)
  fit_lambda_set <- matrix(NA, nrow = len_theta, ncol = length(old_lambda))
  info_set <- matrix(NA, nrow = len_theta, ncol = 4)
  
  fit_b <- old_b
  fit_lambda <- old_lambda
  
  for (i in 1:len_theta) {
    
    if (penalty %in% c("lasso", "scad", "mcp")) pen <- rep(set_theta[i], ncol(z))
    if (penalty == "alasso") pen <- set_theta[i] / abs(tilde_b)
    
    if (n_nonpen != 0) pen[(p - n_nonpen + 1):p] <- 0
    
    fit_EM <- switch(penalty,
                     "lasso" = fun_EM(fit_b, fit_lambda, lr, u, z, trunc, pen, tol, niter),
                     "alasso" = fun_EM(fit_b, fit_lambda, lr, u, z, trunc, pen, tol, niter),
                     "scad" = fun_EM_SCAD(fit_b, fit_lambda, lr, u, z, trunc, pen, tol, niter, a),
                     "mcp" = fun_EM_MCP(fit_b, fit_lambda, lr, u, z, trunc, pen, tol, niter, gamma))
    
    fit_b <- fit_b_set[i,] <- as.numeric(fit_EM$b)
    fit_lambda <- fit_lambda_set[i,] <- as.numeric(fit_EM$lambda)
    cardinality <- sum(fit_b != 0)
    log_pen <- log_penlikelihood(exp(z %*% fit_b), fit_lambda, lr, u, trunc, tol, niter)
    gicv <- -2*log_pen + log(log(n)) * log(p) * cardinality
    fit_nb <- sum(fit_b!=0)
    info_set[i,] <- c(i, set_theta[i], gicv, fit_nb)

    if (save.time == TRUE) {
      gdiff <- ifelse(i > 40, diff(info_set[(i - 20):i, 3]/info_set[1, 3]), 0) # sequence # was 10
      gmin <- ifelse(i > 40, min(info_set[(i - 20):i, 3]) > min(info_set[1:i, 3]), 0)
      
      if((gmin == TRUE) & (all(gdiff > 0))) break
    }
    
    info_seti <- info_set[i,]
    info_seti[2:3] <- sprintf(info_set[i,2:3], fmt = '%#.2f')
    
  }
  
  min_ind <- which.min(info_set[, 3])
  final_theta <- info_set[min_ind, 2]
  final_gic <- info_set[min_ind, 3]
  
  final_b <- fit_b_set[min_ind, ]
  final_lambda <- fit_lambda_set[min_ind,]
  
  if (standardize == TRUE) {
    final_b <- final_b/atrue_sd
    final_lambda <- final_lambda/exp(sum(final_b * atrue_mu))
    fit_b_set <- t(t(fit_b_set)/atrue_sd)
  }
  
  colnames(info_set) <- c("i", "set_theta", "gic", "num_nb")  
  
  results <- list()
  results$b <- final_b
  results$lambda <- final_lambda
  results$theta <- final_theta
  results$gic <- final_gic
  results$b_set <- fit_b_set 
  results$lambda_set <- fit_lambda_set
  results$info_set <- info_set 
  results$n.theta <- n.theta
  
  return(results)
  
}