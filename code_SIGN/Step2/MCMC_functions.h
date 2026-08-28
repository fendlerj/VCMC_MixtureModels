#include <RcppArmadillo.h>
#include"MCMC.h"

Rcpp::List run_MCMC_function(int n_chain, int n_iter, double prior_param_pi, double prior_param_p,
                       int C_max, arma::cube& n_clusters, int seed = -99999, int thin = 5,  
                       int n_burnin = 0);