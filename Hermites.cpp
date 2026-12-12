#include "RcppArmadillo.h"
using namespace Rcpp;

// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export]]
arma::vec lhermite(int v, double gamma){
  
  arma::vec LogH(-v+1); LogH.zeros();
  
  LogH(0) = 0; // h_0(z) = 1;
  LogH(1) = R::pnorm(gamma, 0, 1, false, true) - R::dnorm(gamma,0,1,true);

  for(int i = 2; i <= (-v); i++){
    // LogH(i) = std::log( exp(LogH(i-2)) - gamma*std::exp(LogH[i-1])) - std::log(i-1);
    double x_max  = std::max(LogH(i-2) - std::log(i-1), LogH(i-1) + std::log(gamma) - std::log(i-1));
    LogH(i) = x_max + std::log(exp(LogH(i-2) - std::log(i-1) - x_max) - exp(LogH(i-1) - std::log(i-1) + std::log(gamma) - x_max));
  }
  return(LogH);
}

