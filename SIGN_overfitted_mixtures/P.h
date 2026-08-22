#ifndef P_H
#define P_H

#include <RcppArmadillo.h>
#include <random>

// [[Rcpp::depends(RcppArmadillo)]]

class P {
public:
  //Member variable
  mat current_value;
  double prior_param;
  
  //Constructor
  P(mat& initial_value, double prior_param);
  
  
  //Member function
  void update_current_value(const mat& n_clusters_q, ivec& C_curr,
                            const int C_max, std::default_random_engine& rng);
  
};

#endif //P_H