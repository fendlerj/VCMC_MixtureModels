#include "C.h"

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using namespace Rcpp;
using namespace std;
using namespace arma;

class Vec_C{
public:
  ivec current_value;
  Vec_C(ivec& initial_value):
    current_value(initial_value){};
  
  void update_current_value(const imat& X, std::vector<P>& vec_p_curr, vec& pi_curr,
                            const int C_max, std::default_random_engine& rng){
    
    vec vec_log_proba(C_max);
    
    int num_threads = omp_get_max_threads();
    std::vector<std::default_random_engine> rng_array(num_threads);
    std::uniform_int_distribution<> distrib(1,1331);
    
    for (int i = 0; i < num_threads; ++i) {
      // Seed each RNG differently to ensure different random sequences
      rng_array[i].seed(distrib(rng));
    }
    
    #pragma omp parallel for default(none) \
    shared(current_value, pi_curr, vec_p_curr, X, rng_array) \
    schedule(static)
      for (unsigned i = 0; i < current_value.n_elem; i++) {
        arma::vec vec_log_proba(C_max);
        
        for (int c = 0; c < C_max; c++) {
          vec_log_proba(c) = std::log(pi_curr(c));
          
          int j = 0;
          for (const auto& p_curr : vec_p_curr) {
            vec_log_proba(c) += std::log(p_curr.current_value(X(i, j) - 1, c));
            j += 1;
          }
        }
        vec_log_proba -= log_sum_exp(vec_log_proba);
        
        int tid = omp_get_thread_num();
        current_value(i) = sample_one_int(arma::exp(vec_log_proba), rng_array[tid]);
      }
  }
};
