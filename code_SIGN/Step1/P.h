#ifndef P_H
#define P_H

#include <RcppArmadillo.h>
#include <random>

class P {
public:
  // Member variable
  arma::mat current_value;
  double prior_param;
  
  // Constructor
  P(arma::mat& initial_value, double prior_param);
  
  // Member function
  void update_current_value(const arma::ivec& X, arma::ivec& C_curr,
                            const int C_max,const int S, std::default_random_engine& rng);
  
};

#endif // P_H