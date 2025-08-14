#include <RcppArmadillo.h>
#include "utilities.hpp"

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
double log_penlikelihood(arma::colvec exp_zb, arma::colvec lambda, arma::mat lr, arma::colvec u,  
                  arma::colvec trunc, double tol, int niter) {
  
  
  arma::colvec l = lr.col(0);
  arma::colvec r = lr.col(1);
  int nn = lr.n_rows;
  int kk = u.n_elem;
  
  int iter = 0;
  double distance = tol + 1000;
  arma::colvec distance_all(kk);
  arma::colvec old_lambda = lambda;
  arma::colvec new_lambda(kk);
  arma::mat ew(nn, kk);
  
  // while (distance > tol && iter < niter) {
  //   
  //   ew = fun_ew(exp_zb, old_lambda, lr, u);
  //   new_lambda = fun_updatelambda(exp_zb, ew, lr, u, trunc);
  //   distance_all = arma::abs(new_lambda - old_lambda);
  //   distance = distance_all.max();
  //   old_lambda = new_lambda;
  //   
  //   iter += 1;
  //   
  // }
  
  double distance_num;
  double distance_den;
  
  while (distance > tol && iter < niter) {
    
    distance_num = 0;
    distance_den = 0;
    
    ew = fun_ew(exp_zb, old_lambda, lr, u);
    new_lambda = fun_updatelambda(exp_zb, ew, lr, u, trunc);
    
    for (int i = 0; i < kk; ++i) {
      distance_num += pow(new_lambda[i] - old_lambda[i], 2);
      distance_den += pow(old_lambda[i], 2);
    }
    
    distance = std::sqrt(distance_num/distance_den);
    
    for (int k = 0; k < kk; ++k) {
      old_lambda[k] = new_lambda[k];
    }
    
    iter += 1;
    
  }
  
  
  double value1 = 0;
  double value2 = 0;
  arma::mat target_set1(nn, kk);
  arma::mat target_set2(nn, kk);
  double res = 0;
  
  if (trunc.max() < 0) {
    target_set1 = fun_subless(u, l);
  } else {
    target_set1 = fun_sublr(u, trunc-0.0000000001, l);
  }
  target_set2 = fun_sublr(u, l, r);
  
  
  for (int n = 0; n < nn; ++n) {
    
    value1 = 0;
    value2 = 0;
    
    if (arma::is_finite(r[n])) {
      for (int k = 0; k < kk; ++k) {
        value1 += target_set1(n, k) * exp_zb[n] * new_lambda[k];
        value2 += target_set2(n, k) * exp_zb[n] * new_lambda[k];
      }
      res += -value1 + log(1 - exp(-value2));
    } else {
      for (int k = 0; k < kk; ++k) {
        value1 += target_set1(n, k) * exp_zb[n] * new_lambda[k];
      }
      res += -value1;
    }
    
  }
  
  return res;
  
}
