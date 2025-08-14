fun_cumhazard <- function(lambda, lambda.set, smallest.trunc) {
  
  nlambda <- length(lambda)

  if(missing(smallest.trunc)) smallest.trunc <- 0
  x.coordinate <- c(smallest.trunc, c(lambda.set[, 2]))
  y.coordinate <- c(0, cumsum(lambda))

  fn <- stepfun(x.coordinate, c(0, y.coordinate), right = FALSE, f = 0)

}

fun_hazard <- function(lambda, lambda.set, smallest.trunc) {
  
  nlambda <- length(lambda)
  
  if(missing(smallest.trunc)) smallest.trunc <- 0
  x.coordinate <- c(smallest.trunc, c(lambda.set[, 2]))
  y.coordinate <- c(0, lambda)
  
  fn <- stepfun(x.coordinate, c(0, y.coordinate), right = FALSE, f = 0)
  
}
