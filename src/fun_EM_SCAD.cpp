#include <RcppArmadillo.h>
#include "utilities.hpp"

using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
Rcpp::List fun_EM_SCAD(arma::vec old_b, arma::vec old_lambda, arma::mat lr, arma::vec u, arma::mat z, 
                  arma::vec trunc, arma::vec pen, double tol, int niter, double a) {
  
  arma::vec pre_b = old_b;
  
  int nn = lr.n_rows;
  int kk = u.n_elem;
  int pp = old_b.n_elem;
  int iter = 0;
  double distance = tol + 1000;
  
  arma::vec l = lr.col(0);
  arma::vec r = lr.col(1);
  arma::vec r_star = r;
  arma::mat target_set(nn, kk, fill::zeros);
  
  arma::uvec ids = arma::find_nonfinite(r);
  r_star(ids) = l(ids);
  
  if (trunc.max() < 0) {
    target_set = fun_subless(u, r_star);
  } else {
    target_set = fun_sublr(u, trunc - 0.0000000001, r_star);
  }
  
  arma::vec distance_b(pp, fill::zeros);
  arma::vec distance_lambda(kk, fill::zeros);
  arma::vec eta(nn);
  arma::vec new_lambda(kk, fill::zeros);
  arma::vec dq(nn, fill::zeros);
  arma::mat ddq(nn, nn, fill::zeros);
  arma::vec x(nn);
  arma::vec zero_part(kk, fill::zeros);
  arma::vec den_part(kk, fill::zeros);
  double distance_num = 0;
  double distance_den = 0;
  double yj =0.0;
  double vj =0.0;
  double part1;
  double part2;
  arma::vec temp(nn, fill::zeros);
  arma::vec new_b(pp, fill::zeros);
  arma::vec exp_zb(nn);
  arma::mat ew(nn, kk);
  double diff;
  double xtdQ;
  arma::rowvec XtW(nn);
  
  arma::vec exp_zb_updated(nn);
  arma::vec den_part_updated(kk, fill::zeros);  
  arma::vec eta_updated(nn);
  
  double zj = 0.0;
  double Lambda = 0.0;
  double can_bj;
  double new_obs;
  double current_obs;
  
  while (distance > tol && iter < niter) {
    
    //// E-step
    eta = z * pre_b;
    exp_zb = exp(eta);
    ew = fun_ew(exp_zb, old_lambda, lr, u);
    
    //// M-step
    zero_part.fill(0);
    den_part.fill(0);
    dq.fill(0);
    ddq.fill(0);
    
    // Update zero_part and den_part for gradient and hessian
    for (int k = 0; k < kk; ++k) {  
      for (int n = 0; n < nn; ++n) {
        zero_part[k] += target_set(n, k) * ew(n, k);
        den_part[k] += target_set(n, k) * exp_zb[n];
      }
    }
    
    // Compute gradient and hessian
    for (int k = 0; k < kk; ++k) {
      for (int n = 0; n < nn; ++n) {
        dq[n] += - zero_part[k] * target_set(n, k) * exp_zb[n] / den_part[k] + target_set(n, k) * ew(n, k);
        
        // Hessian update
        for (int nc = 0; nc <= n; ++nc) {
          ddq(n, nc) += zero_part[k] * (-target_set(n, k) * exp_zb[n] * (n == nc) / den_part[k] + target_set(n, k) * exp_zb[n] * target_set(nc, k) * exp_zb[nc] / pow(den_part[k], 2));
          if (n != nc) ddq(nc, n) = ddq(n, nc);
        }
      }
    }
    
    // descent
    // temp.fill(0);
    for (int n = 0; n < nn; ++n) {
      temp[n] = eta[n];
    }
    
    // update beta
    for (int p = 0; p < pp; ++p) {
      
      x = z.col(p);
      
      XtW = x.t() * (-ddq); //1xn
      xtdQ = arma::as_scalar(x.t() * dq); // scalar
      
      part1 = arma::as_scalar(XtW * (eta - temp + x * pre_b[p]));
      part2 = xtdQ;
      
      yj = (part1 + part2)/nn;
      vj = arma::as_scalar(XtW * x)/nn;
      
      zj = yj/vj;
      Lambda = 1/vj;
      
      if (fabs(zj) <= pen[p]) new_b[p] = fun_S(zj, Lambda * pen[p]);
      
      if ((fabs(zj) > pen[p])  & (fabs(zj) <= a * pen[p])) {
        if (fabs(zj) <= (Lambda + 1) * pen[p]) new_b[p] = fun_S(zj, Lambda * pen[p]);
        if (fabs(zj) > (Lambda + 1) * pen[p]) {
          if (zj == fabs(zj)) {
            new_b[p] = (zj - Lambda * pen[p]/(a - 1) * a) / (1 - Lambda/(a - 1));
          } else {
            new_b[p] = (zj + Lambda * pen[p]/(a - 1) * a) / (1 - Lambda/(a - 1));
          }
        }
      }
      
      if (fabs(zj) > a * pen[p]) {
        if (fabs(zj) <= (Lambda + 1) * pen[p]) {
          can_bj = fun_S(zj, Lambda * pen[p]);
          new_obs = pow(zj - can_bj, 2)/2 + Lambda * fun_penSCAD(can_bj, pen[p], a);
          //current_obs = pow(zj - pre_b[p], 2)/2 + Lambda * fun_penSCAD(pre_b[p], pen[p], a);
          current_obs = Lambda * fun_penSCAD(zj, pen[p], a);
          if(new_obs > current_obs) new_b[p] = zj;
          if(new_obs <= current_obs) new_b[p] = can_bj;
        } else {
          new_b[p] = zj;
        }
      }
       
      diff = (pre_b[p] - new_b[p]);
      temp -= x * diff;
    }
    
    // update lambda
    den_part_updated.fill(0);
    eta_updated = z * new_b;
    exp_zb_updated = exp(eta_updated);
    for (int k = 0; k < kk; ++k) {  
      for (int n = 0; n < nn; ++n) {
        den_part_updated[k] += target_set(n, k) * exp_zb_updated[n];
      }
    }
    
    for (int s = 0; s < kk; ++s) {
      new_lambda[s] = zero_part[s]/den_part_updated[s];
    }
    
    // check convergence
    distance_num = 0;
    distance_den = 0;
    
    for (int p2 = 0; p2 < pp; ++p2) {
      distance_num += pow(new_b[p2] - pre_b[p2], 2);
      distance_den += pow(pre_b[p2], 2);
    }
    for (int k2 = 0; k2 < kk; ++k2) {
      distance_num += pow(new_lambda[k2] - old_lambda[k2], 2);
      distance_den += pow(old_lambda[k2], 2);
    }
    
    distance = std::sqrt(distance_num/distance_den);
  
    
    for (int p = 0; p < pp; ++p) {
      pre_b[p] = new_b[p];
    }
    
    for (int k = 0; k < kk; ++k) {
      old_lambda[k] = new_lambda[k];
    }
    
    iter += 1;
    
  }
  
  return Rcpp::List::create(Rcpp::Named("b") = new_b,
                            Rcpp::Named("lambda") = new_lambda,
                            Rcpp::Named("distance") = distance,
                            Rcpp::Named("iters") = iter);
  
  
}
