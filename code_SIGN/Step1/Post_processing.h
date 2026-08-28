#ifndef POST_PROCESSING_H
#define POST_PROCESSING_H

#include <RcppArmadillo.h>
#include <omp.h>

arma::mat compute_similarity_matrix(const arma::mat& mat_C);

int identify_optimal_partition_minBL(arma::mat& mat_C, arma::mat& mean_sim_mat);


#endif //POST_PROCESSING_H