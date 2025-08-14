#include <RcppArmadillo.h>

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
double fun_S(double y, double lambda) {
  
  double res = 0.0;
  
  if (y > lambda) return res = y - lambda;
  if (fabs(y) <= lambda) return res = 0.0;
  if (y < -lambda) return res = y + lambda;
  
  return res;

}
