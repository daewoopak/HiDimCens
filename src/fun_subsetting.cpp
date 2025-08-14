#include <Rcpp.h>

using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix fun_subsetting(NumericVector ind, NumericMatrix m) {
  
  int pp = m.ncol();
  int nsub = ind.size();
  int e;
  
  NumericMatrix subm(nsub, pp);
  
  for (int i = 0; i < nsub; ++i) {
    for (int p = 0; p < pp; ++p) {
      e = ind[i] - 1;
      subm(i, p) = m(e, p);
    }
    
  }
  
  return subm;
  
}

