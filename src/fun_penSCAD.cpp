#include <RcppArmadillo.h>
#include "utilities.hpp"

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
double fun_penSCAD(double b, double pen, double a) {
  
  double penval = 0.0;
  double fb = fabs(b);
  
  if (fb <= pen) {
    penval = pen * fb;
  } 
  
  if ((pen < fb) & (fb <= a * pen)) {
    penval = (-pow(fb, 2) + 2 * a * pen * fb - pow(pen, 2))/(2 * (a - 1)); 
  }
  
  if (fb > a * pen) {
    penval = (a + 1) * pow(pen, 2)/2;
  }
  
  return penval;
  
}


