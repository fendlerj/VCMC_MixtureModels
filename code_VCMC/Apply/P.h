#pragma once 
#include <RcppArmadillo.h>
#include <random>

class P {
public:
  // Member variable
  mat current_value;
  double prior_param;
  
  // Constructor
  P(mat& initial_value, double prior_param);
  
  // Member function
  void update_current_value(const ivec& X, ivec& C_curr,const int C_max,const int S, std::default_random_engine& rng);
  
};

#endif // P_H