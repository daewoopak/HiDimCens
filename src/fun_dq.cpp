#include <RcppArmadillo.h>
#include "utilities.hpp"

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::vec fun_dq(arma::vec zb, arma::mat ew, arma::mat lr, arma::vec u, arma::vec trunc) {
  
  arma::vec l = lr.col(0);
  arma::vec r = lr.col(1);
  int nn = lr.n_rows;
  int kk = u.n_elem;
  
  arma::vec r_star = r;
  
  arma::uvec ids = arma::find_nonfinite(r);
  r_star(ids) = l(ids);
  
  arma::mat target_set(nn, kk, fill::zeros);
  arma::vec value_dq(nn, fill::zeros);
  
  if (trunc.max() < 0) {
    target_set = fun_subless(u, r_star);
  } else {
    target_set = fun_sublr(u, trunc - 0.0000000001, r_star);
  }
  
  arma::vec zero_part(kk, fill::zeros);
  arma::vec den_part(nn, fill::zeros);
  
  for (int k = 0; k < kk; ++k) {  
    for (int n = 0; n < nn; ++n) {
      zero_part(k) += target_set(n, k) * ew(n, k);
      den_part(k) += target_set(n, k) * exp(zb[n]);
    }
  }

  // gradient
  for (int p = 0; p < nn; ++p) {
    for (int k = 0; k < kk; ++k) {
      for (int n = 0; n < nn; ++n) {
        value_dq[p] += - target_set(n, k) * ew(n, k) * target_set(p, k) * exp(zb[p])/den_part[k] + (n == p) * target_set(p, k) * ew(p, k);
      }
     }
  }
  
  return value_dq;
  
}


