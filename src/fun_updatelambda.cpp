#include <RcppArmadillo.h>
#include "utilities.hpp"

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::colvec fun_updatelambda(arma::colvec exp_zb, arma::mat ew, arma::mat lr, arma::colvec u, arma::colvec trunc) {
  
  arma::colvec l = lr.col(0);
  arma::colvec r = lr.col(1);
  arma::colvec r_star = r;
  arma::uvec ids = arma::find_nonfinite(r);
  r_star(ids) = l(ids);
  
  int nn = l.n_elem;
  int kk = u.n_elem;
  
  arma::mat target_set(nn, kk, fill::zeros);
  
  if (trunc.max() < 0) {
    target_set = fun_subless(u, r_star);
  } else {
    target_set = fun_sublr(u, trunc - 0.0000000001, r_star);
  }

  arma::mat tw_sum = target_set % ew;
  
  arma::colvec num(kk, fill::zeros);
  arma::colvec den(kk, fill::zeros);
  
  for (int k = 0; k < kk; ++k) {
    for (int n = 0; n < nn; ++n) {
      num[k] += tw_sum(n, k);
      den[k] += target_set(n, k) * exp_zb[n];
    }
  }
  
  return num/den;
    
}
