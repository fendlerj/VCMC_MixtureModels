#include "MCMC.h"

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using namespace Rcpp;
using namespace std;
using namespace arma;

class MCMC{
public :
  int n_chain;
  int n_iter;
  vector<Chain> list_chain;
  const imat X;
  const int C_max;
  const int S;
  int seed;
  int thin;
  int n_burnin;
  
  MCMC(int n_chain, int n_iter, float prior_param_pi, float prior_param_p,
       const imat& X, const int C_max, const int S, int seed, int thin,  int n_burnin): 
    n_chain{n_chain}, n_iter{n_iter}, X{X}, C_max{C_max}, S{S}, seed{seed}, thin{thin}, n_burnin{n_burnin}{
      
      for (int chain = 0; chain < n_chain; chain++){
        
        // Initialisation of the values by random draws in prior distributions
        vec pi_init{Rcpp::rgamma(C_max, prior_param_pi,1)};
        pi_init /= sum(pi_init);
        
        
        list<mat> list_p_init;
        for(int i = 0; i < X.n_cols; i++){
          mat p_init(max(X.col(i)), C_max);
          for (uword c = 0; c < p_init.n_cols; c++){
            vec random_draw{Rcpp::rgamma(p_init.n_rows, prior_param_p,1)};
            p_init.col(c) = random_draw/sum(random_draw);
          }
          list_p_init.push_back(p_init);
        }
        
        NumericVector prob_c_init(C_max, 1.0/C_max);
        ivec c_init{sample(C_max, X.n_rows, true, prob_c_init)};
        
        Chain new_chain(n_iter, pi_init, list_p_init, c_init, prior_param_pi,
                        prior_param_p, seed + chain, thin, n_burnin);
        
        list_chain.push_back(new_chain);
      }
    };
  
  void run_MCMC(){
    //#pragma omp parallel for num_threads(n_chain)
    for(Chain& chain : list_chain){
      chain.iter_n(X, n_iter, C_max, S);
    }
  };
};