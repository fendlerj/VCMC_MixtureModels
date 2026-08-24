#ifndef MCMC_H
#define MCMC_H

#include <RcppArmadillo.h>
#include <omp.h>

#include"Chain.h"

class MCMC{
public :
  // Member variable
  int n_chain;
  int n_iter;
  std::vector<Chain> list_chain;
  const arma::imat X;
  const int C_max;
  const int S;
  int seed;
  int thin;
  int n_burnin;
  
  // Constructor
  MCMC(int n_chain, int n_iter, float prior_param_pi, float prior_param_p,
       const arma::imat& X, const int C_max, const int S, int seed, int thin,  int n_burnin);
  
  // Member function
  void run_MCMC();
};

#endif // MCMC_H