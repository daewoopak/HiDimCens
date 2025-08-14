#ifndef __UTILITIES__
#define __UTILITIES__

arma::mat fun_sublr(arma::colvec u, arma::colvec l, arma::colvec r);
arma::mat fun_subless(arma::colvec u, arma::colvec lessthan);
arma::mat fun_ew(arma::colvec exp_zb, arma::colvec lambda, arma::mat lr, arma::colvec u);
arma::colvec fun_updatelambda(arma::colvec exp_zb, arma::mat ew, arma::mat lr, arma::colvec u, arma::colvec trunc);
Rcpp::List fun_dq_ddq(arma::colvec exp_zb, arma::mat ew, arma::mat lr, arma::colvec u, arma::colvec trunc);
double fun_S(double y, double lambda);
double fun_xtAx(arma::mat A, arma::vec x);
double fun_penSCAD(double b, double pen, double a);

#endif //__UTILITIES__
