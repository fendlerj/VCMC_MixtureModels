#ifndef BASICS_H
#define BASICS_H

#include <RcppArmadillo.h>
#include <random>

// Function declarations
int sample_one_int(arma::vec probs, std::default_random_engine& rng);

double log_sum_exp(const arma::vec& v);

#endif // BASICS_H