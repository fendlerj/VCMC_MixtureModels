#ifndef FUNCTIONS_SHARDS_MATCHING_H
#define FUNCTIONS_SHARDS_MATCHING_H

#include <RcppArmadillo.h>
#include"../Apply/MCMC.h"

arma::uvec seq(int x, int y);

arma::mat compute_cost_matrix_1it(std::list<arma::mat> list_p_s1, std::list<arma::mat> list_p_s2, int C_1, int C_2, int n_param);

arma::mat compute_cost_matrix_mean_param(arma::mat mean_p_s1, arma::mat mean_p_s2, int C, int n_param);

double compute_P_ij_t(int j, arma::vec& X_i, arma::mat& pi_star, std::vector<arma::cube>& p_star, int t);

arma::mat compute_P_t(arma::mat& X, arma::mat& pi_star, std::vector<arma::cube>& p_star, int t);

arma::mat compute_Q(arma::mat& X, arma::mat& pi_star, std::vector<arma::cube>& p_star);

double compute_cost_matrix_KL_jl(int j, int l, arma::mat& X, arma::mat& E_pi, std::vector<arma::cube>& p_1, std::vector<arma::cube>& p_2);

arma::mat compute_cost_matrix_KL(arma::mat& X, arma::mat& E_pi, std::vector<arma::cube>& p_1, std::vector<arma::cube>& p_2);

#endif //FUNCTIONS_SHARDS_MATCHING_H