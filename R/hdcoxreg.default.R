hdcoxreg.default <- function(l, r, x, unpen.x = NULL, trunc, penalty = "lasso", initial.b = NULL, standardize = TRUE, 
                             tol = 1e-2, n.iter = 100, n.theta = 100, threshold = NULL, save.time = TRUE, ...) {

  match.call()

  # Ensure 'l' and 'r' are numeric and validate their relationship
  l <- as.numeric(l)
  r <- as.numeric(r)
  if (any(r < l)) stop("'l' must be smaller than 'r'.")
  
  # Validate 'x' input
  x <- as.matrix(x)
  if (!is.numeric(x)) stop("'x' must be numeric.")
  names.x <- if (is.null(colnames(x))) paste("x", 1:ncol(x), sep = "") else colnames(x)
  
  # Validate 'unpen.x' input
  if (!is.null(unpen.x)) {
    unpen.x <- as.matrix(unpen.x)
    if (!is.numeric(unpen.x)) stop("'unpen.x' must be numeric.")
    if (!is.matrix(unpen.x)) unpen.x <- matrix(unpen.x, ncol = 1)
    names.unpenx <- if (is.null(colnames(unpen.x))) paste("unpen.x", 1:ncol(unpen.x), sep = "") else colnames(unpen.x)
  } else {
    names.unpenx <- NULL
  }
  
  # Validate 'penalty' argument
  if (!(penalty %in% c("lasso", "alasso", "mcp", "scad"))) {
    stop("Invalid 'penalty' argument. Allowed values are: 'lasso', 'alasso', 'mcp', 'scad'.")
  }
  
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
  
  X <- cbind(x, unpen.x)
  xnames <- c(names.x, names.unpenx)

  arglist <- fun_arglist(l, r, X, trunc, standardize, tol, n.iter)
  arglist$xnames <- xnames
  standardize <- arglist$standardize
  atrue_mu <- arglist$true_mu
  atrue_sd <- arglist$true_sd
  arglist$n_pen <- length(names.x)
  arglist$n_nonpen <- length(names.unpenx)

  if (penalty %in% c('lasso', 'mcp', 'scad')) tilde_b <- NULL
  if (penalty == "alasso") {
    if (is.null(initial.b)) {
      stop("The 'initial.b' argument must be provided when 'penalty' is set to 'alasso'.")
    } else {
      tilde_b <- initial.b
      if (standardize == TRUE) tilde_b <- tilde_b * atrue_sd 
    }
  }

  if (!is.null(threshold)) {
    if(length(threshold) != n.theta) {
      message("'threshold' has been specified; 'n.theta' is automatically set to 'length(threshold)'.")
    }
    n.theta <- length(threshold)
  }
    
  res_fit <- fun_penSurvIC(penalty, arglist, tilde_b, n.theta, threshold, save.time)
  
  results <- list()
  results$xnames <- xnames
  results$penalty <- penalty
  results$b <- res_fit$b
  results$lambda <- res_fit$lambda
  results$theta <- res_fit$theta
  results$gic <- res_fit$gic
  results$n.theta <- n.theta
  results$NPMLE_set <- arglist$set
  results$initial.b <- initial.b
  results$standardize <- standardize
  results$p.penalized <- arglist$n_pen
  results$p.nonpenalized <- arglist$n_nonpen
  results$ind.trunc <- ind.trunc
  
  class(results) <- "hdcoxreg"
  
  results

}

