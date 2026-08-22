#ifndef POST_PROCESSING_H
#define POST_PROCESSING_H

#include <RcppArmadillo.h>

// [[Rcpp::export]]
arma::mat compute_similarity_matrix(arma::mat& mat_C);

// [[Rcpp::export]]
int identify_optimal_partition_minBL(arma::mat& mat_C, arma::mat& mean_sim_mat);

#endif POST_PROCESSING_H
