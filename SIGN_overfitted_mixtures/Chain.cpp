#include "Chain.h"

// [[Rcpp::depends(RcppArmadillo)]]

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
  list<P> list_p_curr;
  Vec_C c_curr;
  
  mat chain_pi;
  list<cube> list_chain_p;
  imat chain_c;
  
  std::default_random_engine rng;
  
  Chain(int n_iter, vec& pi_init, list<mat>& list_p_init, ivec& c_init, double prior_param_pi,
        double prior_param_p, int seed, int thin, int n_burnin):
    
    n_iter(n_iter), pi_curr(pi_init, prior_param_pi),
    c_curr(c_init), thin(thin), n_burnin(n_burnin), 
    n_iter_to_save((n_iter - n_burnin)/thin){
    
    for (mat& p_init:list_p_init){
      P p_curr(p_init, prior_param_p);
      
      list_p_curr.push_back(p_curr);
    }
    
    
    rng.seed(seed);
    
    
    chain_pi.set_size(pi_init.n_rows, n_iter_to_save);
    
    for (mat p_init:list_p_init){
      cube chain_p(p_init.n_rows, p_init.n_cols, n_iter_to_save);
      list_chain_p.push_back(chain_p);
    }
    
    chain_c.set_size(c_init.n_rows, n_iter_to_save);
  };
  
  void iter_1(cube& n_clusters, int iter, const int C_max){
    list<mat> list_p_curr_current_value;
    
    for (int i = 0; i < list_p_curr.size(); i++){
      P p_curr = list_p_curr.front();
      list_p_curr.pop_front();
      p_curr.update_current_value(n_clusters.row(i), c_curr.current_value, C_max, rng);
      list_p_curr.push_back(p_curr);
      
      if((iter > (n_burnin - 1))&(iter % thin == 0)){
        cube chain_p = list_chain_p.front();
        list_chain_p.pop_front();
        chain_p.slice((iter - n_burnin)/thin) = p_curr.current_value;
        list_chain_p.push_back(chain_p);
      }
      list_p_curr_current_value.push_back(p_curr.current_value);
    }
    
    pi_curr.update_current_value(n_clusters, c_curr.current_value, C_max, rng);
    if((iter > (n_burnin - 1))&(iter % thin == 0)){
      chain_pi.col((iter - n_burnin)/thin) = pi_curr.current_value;
    }
    
    
    c_curr.update_current_value(n_clusters, list_p_curr_current_value, pi_curr.current_value, C_max, rng);
    if((iter > (n_burnin - 1))&(iter % thin == 0)){
      chain_c.col((iter - n_burnin)/thin) = c_curr.current_value;
    }
  }
  
  void iter_n(cube& n_clusters, int n_iter, const int C_max){
    for (int iter = 0; iter < n_iter; iter++){
      if (iter % 5000 == 0){
        cout << "iteration " << iter << endl;
      }
      iter_1(n_clusters, iter, C_max);
    };
  }
  
  friend std::ostream& operator<<(std::ostream& os,  Chain const &chain)
  {
    os << "p_curr : \n";
    for (P p_curr:chain.list_p_curr){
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