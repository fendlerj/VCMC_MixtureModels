#ifndef CHAIN_H
#define CHAIN_H

#include <RcppArmadillo.h>
#include <omp.h>

#include"Pi.h"
#include"C.h"
#include"P.h"


class Chain{
public :
  // Member variable
  int n_iter;
  int n_iter_to_save;
  int thin;
  int n_burnin;
  Pi pi_curr;
  std::vector<P> vec_p_curr;
  Vec_C c_curr;
  arma::mat chain_pi;
  std::vector<arma::cube> list_chain_p;
  arma::imat chain_c;
  std::default_random_engine rng;
  
  // Constructor
  Chain(int n_iter, arma::vec& pi_init, std::list<arma::mat>& list_p_init, 
        arma::ivec& c_init, double prior_param_pi,
        double prior_param_p, int seed, int thin, int n_burnin);
  
  // Member function
  void iter_1(const arma::imat& X, int iter, const int C_max, const int S);
  void iter_n(const arma::imat& X, int n_iter, const int C_max, const int S);
  friend std::ostream& operator<<(std::ostream& os,  Chain const &chain);
};

#endif // CHAIN_H