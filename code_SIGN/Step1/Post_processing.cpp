#include "Post_processing.h"

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using namespace Rcpp;


// [[Rcpp::export]]
arma::mat compute_similarity_matrix(const arma::mat& mat_C) {
  const arma::uword n_rows = mat_C.n_rows;
  const arma::uword n_cols = mat_C.n_cols;
  arma::mat similarity_mat(n_rows, n_rows, arma::fill::eye);
  
#pragma omp parallel for default(none) \
  shared(n_rows, n_cols, mat_C, similarity_mat) \
    schedule(static)
  for (arma::uword i = 0; i < n_rows; ++i) {
    for (arma::uword j = i + 1; j < n_rows; ++j) {
      arma::uword match_count = 0;
      for (arma::uword k = 0; k < n_cols; ++k) {
        if (mat_C.at(i, k) == mat_C.at(j, k)) {
          match_count++;
        }
      }
      double sim_val = static_cast<double>(match_count) / n_cols;
      similarity_mat.at(i, j) = sim_val;
      similarity_mat.at(j, i) = sim_val;
    }
  }
  return similarity_mat;
}

// [[Rcpp::export]]
int identify_optimal_partition_minBL(arma::mat& mat_C, arma::mat& mean_sim_mat){
  int min_iter = 0 ;
  double max_dist = std::numeric_limits<double>::max();
  double dist_iter = 0;
  for (arma::uword iter = 0; iter < mat_C.n_cols; iter++){
    arma::mat similarity_mat_iter(mat_C.n_rows, mat_C.n_rows, arma::fill::eye);
    for (arma::uword indiv = 0; indiv < mat_C.n_rows; indiv++){
      for (arma::uword other_indiv = (indiv +1); other_indiv < mat_C.n_rows; other_indiv++){
        if (mat_C(indiv, iter) == mat_C(other_indiv, iter)){
          similarity_mat_iter(indiv, other_indiv) += 1;
          similarity_mat_iter(other_indiv, indiv) += 1;
        };
      };
    };
    dist_iter = accu(pow((mean_sim_mat - similarity_mat_iter),2));
    if(dist_iter < max_dist){min_iter = iter;};
  };
  return min_iter;
}


