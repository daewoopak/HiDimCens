#include <RcppArmadillo.h>

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::mat fun_sublr(arma::colvec u, arma::colvec l, arma::colvec r) {

  int nn = l.n_elem;
  int kk = u.n_elem;

  arma::mat result(nn, kk);

  for (int n = 0; n < nn; ++n) {

    for (int k = 0; k < kk; ++k) {

      // result(n, k) = (r(n) < 100000000000000) & (u[k] > l(n)) & (u[k] <= r(n));
      // result(n, k) = arma::is_finite(r(n)) & (u[k] > l(n) & (u[k] <= r(n));
      result(n, k) = arma::is_finite(r(n)) & (u[k] > l[n]) & (u[k] <= r[n]);
      
    }

  }

  return result;

}

