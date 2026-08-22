#ifndef CHAIN_H
#define CHAIN_H

#include <RcppArmadillo.h>
#include"Pi.h"
#include"C.h"
#include"P.h"
class Chain{
public :
  //Member variable 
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
  
  //Constructor
  Chain(int n_iter, vec& pi_init, list<mat>& list_p_init, ivec& c_init, double prior_param_pi,
        double prior_param_p, int seed, int thin, int n_burnin);
  
  //Member function
  void iter_1(cube& n_clusters, int iter, const int C_max);
  void iter_n(cube& n_clusters, int n_iter, const int C_max);
  friend std::ostream& operator<<(std::ostream& os,  Chain const &chain);
};

#endif //CHAIN_H