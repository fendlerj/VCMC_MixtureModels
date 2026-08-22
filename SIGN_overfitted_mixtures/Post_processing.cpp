#include "Post_porocessing.h"

// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;


// [[Rcpp::export]]
arma::mat compute_similarity_matrix(arma::mat& mat_C){
  mat similarity_mat(mat_C.n_rows, mat_C.n_rows, fill::eye);
  similarity_mat *= mat_C.n_cols;
  for (uword indiv = 0; indiv < mat_C.n_rows; indiv++){
    for (uword iter = 0; iter < mat_C.n_cols; iter++){
      for (uword other_indiv = (indiv +1); other_indiv < mat_C.n_rows; other_indiv++){
        if (mat_C(indiv, iter) == mat_C(other_indiv, iter)){
          similarity_mat(indiv, other_indiv) += 1;
          similarity_mat(other_indiv, indiv) += 1;
        };
      };
    };
  };
  similarity_mat /= mat_C.n_cols;
  return similarity_mat;
}

// [[Rcpp::export]]
int identify_optimal_partition_minBL(arma::mat& mat_C, arma::mat& mean_sim_mat){
  int min_iter = 0 ;
  double max_dist = std::numeric_limits<double>::max();
  double dist_iter = 0;
  for (uword iter = 0; iter < mat_C.n_cols; iter++){
    mat similarity_mat_iter(mat_C.n_rows, mat_C.n_rows, fill::eye);
    for (uword indiv = 0; indiv < mat_C.n_rows; indiv++){
      for (uword other_indiv = (indiv +1); other_indiv < mat_C.n_rows; other_indiv++){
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


