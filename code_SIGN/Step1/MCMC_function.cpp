#include"MCMC_function.h"

// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace std;
using namespace arma;



// [[Rcpp::export("run_MCMC_function_step1")]]
List run_MCMC_function(int n_chain, int n_iter, double prior_param_pi, double prior_param_p,
                             imat& X,  int C_max, int S, int seed, int thin,  
                             int n_burnin){
  
  if (!(seed >= 0)){ 
    std::random_device r;
    int seed = r();
    seed = std::abs(seed);
  }
  
  MCMC mcmc(n_chain, n_iter, prior_param_pi, prior_param_p, X, C_max, S, seed, thin, n_burnin);
  mcmc.run_MCMC();
  List ret;
  
  
  int num_chain{1};
  for(Chain& chain : mcmc.list_chain){
    List sub_ret;
    sub_ret["pi"] = chain.chain_pi;
    int num_p{1};
    for (cube& chain_p : chain.list_chain_p){
      sub_ret["p" + std::to_string(num_p)] = chain_p;
      num_p += 1;
    }
    sub_ret["C"] = chain.chain_c;
    string str_num_chain = to_string(num_chain);
    ret["Chain" + str_num_chain] = sub_ret;
    num_chain += 1;
  }
  
  return ret;
}