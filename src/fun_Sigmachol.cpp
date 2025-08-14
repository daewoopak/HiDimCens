#include <RcppArmadillo.h>
#include "utilities.hpp"

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::mat fun_gen(int n, int p, double rho) {

  arma::mat chol_Sigma(p, p, fill::zeros);

  for (int j = 0; j < p; ++j) {
      for (int k = 0; k < (p-j); ++k) {
        if (j == 0) {
          chol_Sigma(0, k) = pow(rho, k);  
        } else {
          chol_Sigma(j, j + k) = sqrt(1 - pow(rho,2)) * pow(rho, k);
        }
      }
    }
  
  return randn(n, p) * chol_Sigma;
  
}
