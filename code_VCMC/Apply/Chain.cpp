#include "Chain.h"

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using namespace Rcpp;
using namespace std;
using namespace arma;

class Chain{
public :
  int n_iter;
  int n_iter_to_save;
  int thin;
  int n_burnin;
  Pi pi_curr;
  std::vector<P> vec_p_curr;
  Vec_C c_curr;
  
  mat chain_pi;
  std::vector<cube> list_chain_p;
  imat chain_c;
  
  std::default_random_engine rng;
  
  Chain(int n_iter, vec& pi_init, list<mat>& list_p_init, 
        ivec& c_init, double prior_param_pi,
        double prior_param_p, int seed, int thin, int n_burnin):
    n_iter(n_iter), pi_curr(pi_init, prior_param_pi),
    c_curr(c_init), thin(thin), n_burnin(n_burnin), 
    n_iter_to_save((n_iter - n_burnin)/thin){
    
    vec_p_curr.reserve(list_p_init.size()); // Pre-allocate memory to avoid reallocations
    
    for (mat& p_init : list_p_init) {
      vec_p_curr.emplace_back(p_init, prior_param_p); // Use emplace_back for efficient construction
    }
    
    rng.seed(seed);
    
    
    chain_pi.set_size(pi_init.n_rows, n_iter_to_save);
    
    list_chain_p.reserve(list_p_init.size());
    for (mat& p_init:list_p_init){
      cube chain_p(p_init.n_rows, p_init.n_cols, n_iter_to_save);
      list_chain_p.push_back(chain_p);
    }
    
    chain_c.set_size(c_init.n_rows, n_iter_to_save);
  };
  
  void iter_1(const imat& X, int iter, const int C_max, const int S){
    
    int num_threads = omp_get_max_threads();
    std::vector<std::default_random_engine> rng_array(num_threads);
    std::uniform_int_distribution<> distrib(1,1331);
    
    for (int i = 0; i < num_threads; ++i) {
      // Seed each RNG differently to ensure different random sequences
      rng_array[i].seed(distrib(rng));
    }
    
#pragma omp parallel for default(none)       \
    shared(vec_p_curr, X, c_curr, rng_array) \
      schedule(static)
      for (int i = 0; i < vec_p_curr.size(); ++i) {
        // Ensure you use thread-local RNGs here
        vec_p_curr[i].update_current_value(X.col(i), c_curr.current_value, C_max, S, rng_array[omp_get_thread_num()]);
      }
    
    if((iter > (n_burnin - 1))&(iter % thin == 0)){
      for (int i = 0; i < vec_p_curr.size(); ++i) {
        list_chain_p[i].slice((iter - n_burnin)/thin) = vec_p_curr[i].current_value;
      }
    }
    
    
    pi_curr.update_current_value(c_curr.current_value, C_max, S, rng);
    if((iter > (n_burnin - 1))&(iter % thin == 0)){
      chain_pi.col((iter - n_burnin)/thin) = pi_curr.current_value;
    }
    
    
    c_curr.update_current_value(X, vec_p_curr, pi_curr.current_value, C_max, rng);
    if((iter > (n_burnin - 1))&(iter % thin == 0)){
      chain_c.col((iter - n_burnin)/thin) = c_curr.current_value;
    }
  }
  
  void iter_n(const imat& X, int n_iter, const int C_max, const int S){
    for (int iter = 0; iter < n_iter; iter++){
      if (iter % 500 == 0){
        cout << "iteration " << iter << endl;
      }
      iter_1(X, iter, C_max, S);
    };
  }
  
  friend std::ostream& operator<<(std::ostream& os,  Chain const &chain)
  {
    os << "p_curr : \n";
    //for (P p_curr:chain.list_p_curr){
    for (P p_curr:chain.vec_p_curr){
      os << p_curr.current_value;
      os << "\n";
    }
    os << "pi_curr : \n";
    os << chain.pi_curr.current_value;
    os << "\n";
    os << "c_curr : \n";
    for (sword c = 1; c<= max(chain.c_curr.current_value); c++){
      os << c << " : ";
      os << sum(chain.c_curr.current_value== c)<< "\n";
    };
    os << "\n";
    return os;
  }
};