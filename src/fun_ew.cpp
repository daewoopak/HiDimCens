#include <RcppArmadillo.h>
#include "utilities.hpp"

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::mat fun_ew(arma::colvec exp_zb, arma::colvec lambda, arma::mat lr, arma::colvec u) {
  
  arma::colvec l = lr.col(0);
  arma::colvec r = lr.col(1);
  
  int nn = l.n_elem;
  int kk = u.n_elem;
  
    
  arma::mat tl_set = (exp_zb * lambda.t()) % fun_sublr(u, l, r);
  arma::colvec denom = 1 - exp(-arma::sum(tl_set, 1)) ;
  
  arma::mat ew(tl_set.n_rows, tl_set.n_cols, fill::zeros);
  
  for (int n = 0; n < nn; ++n) {
    for (int k = 0; k < kk; ++k) {
      ew(n, k) = tl_set(n, k)/denom[n];
    }
  }
  
  arma::uvec ids = arma::find_nonfinite(ew);
  ew.elem(ids).fill(0);

  return ew;
}