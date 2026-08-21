#pragma once 

#include "Pi.h"

// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace std;
using namespace arma;


class Pi {
public:
  double prior_param;
  vec current_value;
  
  Pi(vec initial_value, double prior_param):
    prior_param(prior_param){
    current_value = initial_value;
  };
  
  void update_current_value(ivec& C_curr, const int C_max, const int S, std::default_random_engine& rng){
    double param_dirichlet;
    for(int c = 0; c < C_max; c++){
      param_dirichlet = 0;
      param_dirichlet += arma::sum(C_curr == (c + 1));
      param_dirichlet += (prior_param - 1)/((double)S) + 1.;
      std::gamma_distribution<double> dist(param_dirichlet, 1.0);
      current_value(c) = dist(rng);
    };
    current_value /= ((double)sum(current_value));
  }
  
};