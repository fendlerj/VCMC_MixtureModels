#ifndef PI_H
#define PI_H

#include <RcppArmadillo.h>
#include <random>



class Pi {
public:
  //Member variables
  double prior_param;
  arma::vec current_value;

  //Constructor
  Pi(arma::vec initial_value, double prior_param);
  
  //Member functions
  void update_current_value(arma::cube& n_clusters, arma::ivec& C_curr, 
                            const int C_max, std::default_random_engine& rng);
};

#endif //PI_H