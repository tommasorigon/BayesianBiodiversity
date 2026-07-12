#include <Rcpp.h>
#include <algorithm>
#include <cmath>

using namespace Rcpp;

// [[Rcpp::export]]
NumericVector rStickBreaking(double alpha, double sigma,
                             std::string truncation_method = "dynamic",
                             double prob_cutoff = 0.99,
                             int static_cutoff = 1000) {
  
  const double shape1 = 1.0 - sigma;   // constant: computed only once
  std::vector<double> weights;
  double remaining = 1.0;              // length of the unbroken stick
  
  if (truncation_method == "dynamic") {
    const double threshold = 1.0 - prob_cutoff;
    int h = 0;
    do {
      h++;
      double beta = R::rbeta(shape1, alpha + h * sigma);
      weights.push_back(beta * remaining);
      remaining *= (1.0 - beta);
    } while (remaining > threshold);
    
  } else { // "static"
    weights.reserve(static_cutoff + 1);
    for (int h = 1; h <= static_cutoff; h++) {
      double beta = R::rbeta(shape1, alpha + h * sigma);
      weights.push_back(beta * remaining);
      remaining *= (1.0 - beta);
    }
  }
  
  // Residual weight = the unbroken remainder of the stick (equals 1 - sum(weights))
  weights.push_back(remaining);
  
  return wrap(weights);
}

// [[Rcpp::export]]
List rStickBreaking_vectorized(NumericVector alphas, 
                               double sigma = 0.0,
                               std::string truncation_method = "dynamic",
                               double prob_cutoff = 0.99,
                               int static_cutoff = 1000) {
  
  List results(alphas.size());
  
  for (int i = 0; i < alphas.size(); i++) {
    results[i] = rStickBreaking(alphas[i], sigma, truncation_method, 
                                prob_cutoff, static_cutoff);
  }
  
  return results;
}