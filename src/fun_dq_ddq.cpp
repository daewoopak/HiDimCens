#include <RcppArmadillo.h>
#include "utilities.hpp"

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
Rcpp::List fun_dq_ddq(arma::colvec exp_zb, arma::mat ew, arma::mat lr, arma::colvec u, arma::colvec trunc) {
  
  arma::colvec l = lr.col(0);
  arma::colvec r = lr.col(1);
  int nn = lr.n_rows;
  int kk = u.n_elem;
  
  arma::colvec r_star = r;
  
  arma::uvec ids = arma::find_nonfinite(r);
  r_star(ids) = l(ids);
  
  arma::mat target_set(nn, kk, fill::zeros);
  arma::colvec value_dq(nn, fill::zeros);
  arma::mat value_ddq(nn, nn, fill::zeros);
  
  
  
  if (trunc.max() < 0) {
    target_set = fun_subless(u, r_star);
  } else {
    target_set = fun_sublr(u, trunc - 0.0000000001, r_star);
  }
  
  arma::colvec zero_part(kk, fill::zeros);
  arma::colvec den_part(nn, fill::zeros);
  
  for (int k = 0; k < kk; ++k) {  
    for (int n = 0; n < nn; ++n) {
      zero_part(k) += target_set(n, k) * ew(n, k);
      den_part(k) += target_set(n, k) * exp_zb[n];
    }
  }
  

  // gradient & hessian
  for (int k = 0; k < kk; ++k) {
    for (int n = 0; n < nn; ++n) {
      value_dq[n] += - zero_part[k] * target_set(n, k) * exp_zb[n]/den_part[k] + target_set(n, k) * ew(n, k);
      for (int nc = 0; nc < nn; ++nc) {
        value_ddq(n, nc) += zero_part[k] * (-target_set(n, k) * exp_zb[n] * (n == nc)/den_part[k] + target_set(n, k) * exp_zb[n] * target_set(nc, k) * exp_zb[nc] / pow(den_part[k], 2));
      }
    }
  }
  
  return List::create(Named("dq") = value_dq,
                      Named("dqq") = value_ddq);
  
}


