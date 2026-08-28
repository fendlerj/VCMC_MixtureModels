#ifndef C_H
#define C_H

#include <RcppArmadillo.h>
#include "basics.h"

class Vec_C{
  
public:
  //Member variable
  arma::ivec current_value;
  
  //Constructor
  Vec_C(arma::ivec& initial_value);
  
  //Member function
  void update_current_value(const arma::cube& n_clusters, 
                            std::list<arma::mat>& list_p_curr, arma::vec& pi_curr,
                            const int C_max, std::default_random_engine& rng);
};

#endif //C_H