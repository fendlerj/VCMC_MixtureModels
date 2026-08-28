#include "basics.h"

// [[Rcpp::depends(RcppArmadillo)]]

using namespace arma;
using namespace std;

int sample_one_int(vec probs, std::default_random_engine& rng){
  vec cumulative_prob = cumsum(probs);
  //cout << cumulative_prob << endl;
  std::uniform_real_distribution<double> dis(0.0,1.0);
  
  double u{dis(rng)};
  
  int res = 1;
  while((res < probs.n_elem) & (cumulative_prob(res - 1)< u)){
    res += 1;
  }
  return res;
}

double log_sum_exp(const arma::vec& v) {
  double max_val = v.max();  // Find the max value to improve stability
  return max_val + log(sum(exp(v - max_val)));
}