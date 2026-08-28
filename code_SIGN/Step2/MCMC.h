#ifndef MCMC_H
#define MCMC_H

#include <RcppArmadillo.h>
#include <omp.h>
#include "Chain.h"


class MCMC{
public :
  //Member variables
  int n_chain;
  int n_iter;
  std::vector<Chain> list_chain;
  arma::cube n_clusters;
  const int C_max;
  const unsigned int N;
  int seed;
  int thin;
  int n_burnin;
  
  //Constructor
  MCMC(int n_chain, int n_iter, float prior_param_pi, float prior_param_p,
       arma::cube& n_clusters, const int C_max, int seed, int thin,  int n_burnin);
  
  //Member function
  void run_MCMC();
};

#endif //MCMC_H