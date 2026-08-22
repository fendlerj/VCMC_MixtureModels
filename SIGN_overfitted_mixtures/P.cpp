#pragma once

#include "P.h"
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace std;
using namespace arma;


class P {
public:
  mat current_value;
  double prior_param;
  P(mat& initial_value, double prior_param): 
    current_value(initial_value), prior_param(prior_param) {
  };
  
  void update_current_value(const mat& n_clusters_q, ivec& C_curr,
                            const int C_max, std::default_random_engine& rng) {
    double param_dirichlet;
    for (int c = 0; c < C_max; c++){
      for (uword k = 0; k < current_value.n_rows; k++){
        param_dirichlet = 0;
        for(int s = 0; s < C_curr.size(); s++){
          if(C_curr[s] == (c + 1)){
            param_dirichlet += n_clusters_q(k,s);
          }
        }
        param_dirichlet += prior_param ;
        std::gamma_distribution<double> dist(param_dirichlet, 1.0);
        current_value(k,c) = dist(rng);
      };
      current_value.col(c) /= ((double)sum(current_value.col(c)));
    };
  }
  
};