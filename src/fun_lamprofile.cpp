#include <RcppArmadillo.h>
#include "utilities.hpp"

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::colvec fun_lamprofile(arma::colvec exp_zb, arma::mat lr, arma::colvec u, 
                            arma::colvec trunc, double tol, int niter) {
  
  int nn = lr.n_rows;   // Number of rows in 'lr'
  int kk = u.n_elem;    // Number of elements in 'u'
  double lambda0 = 1.00 / u.n_elem;  // Initial lambda
  
  int iter = 0;
  double distance = tol + 1000;
  arma::colvec distance_all(kk, fill::zeros);
  
  arma::colvec old_lambda(kk, fill::value(lambda0));  // Initialize 'old_lambda' with lambda0
  arma::colvec new_lambda = old_lambda;
  arma::mat ew(nn, kk, fill::zeros);
  
  double distance_num = 0;
  double distance_den = 0;
  
  // Iteration loop for updating lambda values
  while (distance > tol && iter < niter) {
    
    // Compute the weights
    ew = fun_ew(exp_zb, old_lambda, lr, u);
    
    // Update lambda values
    new_lambda = fun_updatelambda(exp_zb, ew, lr, u, trunc);
    
    // Reset distance counters
    distance_num = 0;
    distance_den = 0;
    
    // Compute the distance between new and old lambda values
    for (int i = 0; i < kk; ++i) {
      distance_num += std::pow(new_lambda[i] - old_lambda[i], 2);
      distance_den += std::pow(old_lambda[i], 2);
    }
    
    // Calculate the relative distance
    distance = std::sqrt(distance_num / distance_den);
    
    // Update old_lambda for next iteration
    old_lambda = new_lambda;
    
    iter++;
  }
  
  return old_lambda;
}

