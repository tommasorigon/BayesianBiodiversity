#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
IntegerVector rPY(int size, double alpha, double sigma) {
  if (size == 1) {
    return IntegerVector::create(1);
  }
  
  // Initialize the counts vector with the first element being 1
  std::vector<int> counts(1, 1);
  
  // Loop through from 2 to 'size'
  for (int n = 2; n <= size; ++n) {
    int K = counts.size();
    
    // Calculate probability of creating a new table
    double prob_new = (alpha + K * sigma) / (n - 1 + alpha);
    
    // Calculate probabilities for existing tables
    std::vector<double> prob_old(K);
    for (int k = 0; k < K; ++k) {
      prob_old[k] = (counts[k] - sigma) / (n - 1 + alpha);
    }
    
    // Combine probabilities into one vector
    std::vector<double> prob(K + 1);
    prob[0] = prob_new;
    for (int k = 0; k < K; ++k) {
      prob[k + 1] = prob_old[k];
    }
    
    // Sample from the combined probability vector
    double u = R::runif(0, 1);
    double cumulative_prob = 0.0;
    int x = 0;
    for (int k = 0; k < prob.size(); ++k) {
      cumulative_prob += prob[k];
      if (u <= cumulative_prob) {
        x = k;
        break;
      }
    }
    
    // Update counts based on the sampled index
    if (x == 0) {
      counts.push_back(1);
    } else {
      counts[x - 1] += 1;
    }
  }
  
  // Convert the std::vector to IntegerVector to return to R
  return wrap(counts);
}