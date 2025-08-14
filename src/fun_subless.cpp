#include <RcppArmadillo.h>

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::mat fun_subless(arma::colvec u, arma::colvec lessthan) {

  int nn = lessthan.n_elem;
  int kk = u.n_elem;
  
  arma::mat result(nn, kk);

  for (int n = 0; n < nn; ++n) {

    for (int k = 0; k < kk; ++k) {

      result(n, k) = (u[k] <= lessthan(n));

    }

  }

  return result;

}
