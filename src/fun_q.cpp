#include <RcppArmadillo.h>
#include "utilities.hpp"

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
double fun_q(arma::colvec zb, arma::mat ew, arma::mat lr, arma::colvec u, arma::colvec trunc) {
  
  arma::colvec l = lr.col(0);
  arma::colvec r = lr.col(1);
  int nn = lr.n_rows;
  int kk = u.n_elem;
  
  arma::colvec r_star = r;
  
  arma::uvec ids = arma::find_nonfinite(r);
  r_star(ids) = l(ids);
  
  arma::mat target_set(nn, kk, fill::zeros);
  double value_q = 0;
  
  if (trunc.max() < 0) {
    target_set = fun_subless(u, r_star);
  } else {
    target_set = fun_sublr(u, trunc - 0.0000000001, r_star);
  }
  
  arma::colvec den_part(nn, fill::zeros);
  
  for (int k = 0; k < kk; ++k) {  
    for (int n = 0; n < nn; ++n) {
      den_part(k) += target_set(n, k) * exp(zb[n]);
    }
  }
  
  // q
  for (int k = 0; k < kk; ++k) {
    for (int n = 0; n < nn; ++n) {
      value_q += target_set(n, k) * ew(n, k) * (-std::log(den_part[k]) + zb[n]);
    }
  }
  
  return value_q;
  
}


