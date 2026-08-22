#pragma once 

#include "C.h"

// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace std;
using namespace arma;


class Vec_C{
public:
  ivec current_value;
  Vec_C(ivec& initial_value):
    current_value(initial_value){};
  
  void update_current_value(const cube& n_clusters, list<mat>& list_p_curr, vec& pi_curr,
                            const int C_max, std::default_random_engine& rng){
    
    vec vec_log_proba(C_max);
    for (unsigned i = 0; i < current_value.n_elem; i++){
      for(int c = 0; c < C_max; c++) {
        vec_log_proba(c) = sum(n_clusters.slice(i).row(1));
        vec_log_proba(c) *= log(pi_curr(c));
        int j = 0;
        for (mat p_curr:list_p_curr){
          int K_j = p_curr.n_rows;
          for(int k = 0 ; k < K_j; k++){
            vec_log_proba(c) += n_clusters(j,k,i)*log(p_curr(k, c));
          }
          j+= 1;
        }
      }
      vec_log_proba -= log_sum_exp(vec_log_proba);
      current_value(i) = sample_one_int(exp(vec_log_proba), rng);
    }
  }
};
