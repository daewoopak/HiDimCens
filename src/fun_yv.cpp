#include <RcppArmadillo.h>
#include "utilities.hpp"

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
Rcpp::List fun_yv(arma::vec old_b, arma::vec old_lambda, arma::mat lr, arma::vec u, arma::mat z, 
                  arma::vec trunc) {
  
  int nn = lr.n_rows;
  int kk = u.n_elem;
  int pp = old_b.n_elem;
  
  arma::vec l = lr.col(0);
  arma::vec r = lr.col(1);
  arma::vec exp_zb(nn);
  arma::vec r_star = r;
  arma::mat target_set(nn, kk);
  arma::mat ew(nn, kk);
  arma::vec szb(nn);
  arma::vec eta(nn);
  
  arma::uvec ids = arma::find_nonfinite(r);
  r_star(ids) = l(ids);
  
  if (trunc.max() < 0) {
    target_set = fun_subless(u, r_star);
  } else {
    target_set = fun_sublr(u, trunc - 0.0000000001, r_star);
  }
  
  arma::vec distance_b(pp);
  arma::vec distance_lambda(kk);
  arma::vec dq(nn, fill::zeros);
  arma::mat ddq(nn, nn, fill::zeros);
  arma::mat ddq2(nn, nn, fill::zeros);
  arma::vec zero_part(kk, fill::zeros);
  arma::vec den_part(kk, fill::zeros);
  arma::vec x(nn);
  double xtdQ;
  double xtWx = 0;
  arma::vec yj(pp, fill::zeros);
  arma::vec vj(pp, fill::zeros);
  
  //// E-step
  szb = z * old_b;
  eta = szb;
  exp_zb = exp(szb);
  ew = fun_ew(exp_zb, old_lambda, lr, u);
  
  //// M-step
  zero_part.fill(0);
  den_part.fill(0);
  dq.fill(0);
  ddq.fill(0);
  ddq2.fill(0);
  
  for (int k = 0; k < kk; ++k) {  
    for (int n = 0; n < nn; ++n) {
      zero_part(k) += target_set(n, k) * ew(n, k);
      den_part(k) += target_set(n, k) * exp_zb[n];
    }
  }
  
  // gradient & hessian
  for (int k = 0; k < kk; ++k) {
    for (int n = 0; n < nn; ++n) {
      dq[n] += - zero_part[k] * target_set(n, k) * exp_zb[n]/den_part[k] + target_set(n, k) * ew(n, k);
      for (int nc = 0; nc <= n; ++nc) {
        ddq(n, nc) += zero_part[k] * (-target_set(n, k) * exp_zb[n] * (n == nc)/den_part[k] + target_set(n, k) * exp_zb[n] * target_set(nc, k) * exp_zb[nc] / pow(den_part[k], 2));
      }
    }
  }
  
  for (int p = 0; p < pp; ++p) {

    x = z.col(p);

    xtWx = 0;
    for (int nr = 0; nr < nn; ++nr) {
      for (int nc = 0; nc <= nr; ++nc) {
        xtWx += ((nc != nr) + 1) * (-ddq(nr, nc)) * x[nr] * x[nc];
      }
    }
    
    xtdQ = arma::as_scalar(x.t() * dq); // scalar

    yj[p] = xtdQ/nn;
    vj[p] = xtWx/nn;

  }

  return Rcpp::List::create(Rcpp::Named("y") = yj,
                            Rcpp::Named("v") = vj);
  
}
