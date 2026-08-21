#ifndef MCMC_FUNCTION_H
#define MCMC_FUNCTION_H

#include <RcppArmadillo.h>
#include <random>
#include"MCMC.h"

// [[Rcpp::export("run_MCMC_function")]]
Rcpp::List run_MCMC_function(int n_chain, 
                             int n_iter, 
                             double prior_param_pi, 
                             double prior_param_p,
                             arma::imat& X, 
                             int C_max, 
                             int S, 
                             int seed = -99999, 
                             int thin = 5,  
                             int n_burnin = 0);

#endif // MCMC_FUNCTION_H