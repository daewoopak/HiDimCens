#include <RcppArmadillo.h>
#include "utilities.hpp"

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::mat fun_sd(arma::mat x) {

  arma::mat sd_x = arma::stddev(x, 1, 0);

  return sd_x;
  
}

// 
// x <- matrix(rnorm(12),3, 4)
//  
//  fun_std(x) 
// colMeans(x)  
//   
