#ifndef P_H
#define P_H

#include <RcppArmadillo.h>

class P {
public:
  //Member variables
  arma::mat current_value;
  double prior_param;
  
  //Constructor
  P(arma::mat& initial_value, double prior_param);
  
  void update_current_value(const arma::mat& n_clusters_q, arma::ivec& C_curr,
                            const int C_max, std::default_random_engine& rng);
};


#endif //P_H