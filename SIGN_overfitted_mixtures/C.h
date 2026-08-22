#ifndef C_H
#define C_H

#include <RcppArmadillo.h>
#include "./basics.cpp"


class Vec_C{
public:
  // Member variable
  ivec current_value;
  
  // Constructor
  Vec_C(ivec& initial_value);
  
  // Member function
  void update_current_value(const cube& n_clusters, list<mat>& list_p_curr, vec& pi_curr,
                            const int C_max, std::default_random_engine& rng);
};

#endif // C_H