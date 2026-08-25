#ifndef VCMC_AGGREGATE_H
#define VCMC_AGGREGATE_H

#include <random>
#include <RcppArmadillo.h>
#include <chrono>
#include <iostream>
#include <fstream>

//#include"ContingencyTable.h"



void write_results(std::string& path_results, int n_iter, double ELBO_curr, 
                   arma::mat& M_curr, double execution_time);


Rcpp::IntegerVector select_elements(Rcpp::IntegerVector x, 
                                    Rcpp::IntegerVector indices);

Rcpp::IntegerVector shuffle_integers(Rcpp::IntegerVector& x, std::mt19937& g);

double esp_ELBO(const arma::mat& M, const arma::mat& pi_i, 
                const std::vector<arma::cube>& p_i, const int C, const int Q, 
                const Rcpp::IntegerVector& K_q, const double alpha, 
                const arma::mat& contingency_table, const arma::vec& beta);

double ELBO(const arma::mat& M, const int I, const arma::cube& pi, 
            const std::vector<std::vector<arma::cube>>& p, const int C, 
            const int Q, const Rcpp::IntegerVector& K_q, const double alpha, 
            const arma::vec& beta, const arma::mat& contingency_table);



arma::mat gradient_descent_lambda(const arma::vec eta, const arma::mat& M_n, 
                                  const arma::cube& pi, 
                                  const std::vector<std::vector<arma::cube>>& p,
                                  const int C, const int Q, 
                                  const Rcpp::IntegerVector& K_q, 
                                  const double alpha, const arma::vec& beta, 
                                  const arma::mat& contingency_table,
                                  const Rcpp::IntegerVector& batch_indices_shuffled);

arma::mat gradient_descent_mu_d(const int d, const arma::vec eta, 
                                const arma::mat& M_n, const arma::cube& pi, 
                                const std::vector<std::vector<arma::cube>>& p, 
                                const int C, const int Q, 
                                const Rcpp::IntegerVector& K_q, const double alpha, 
                                const arma::vec& beta, const arma::mat& contingency_table,
                                const Rcpp::IntegerVector& batch_indices_shuffled);

double find_rho(arma::vec& u);

arma::mat projection(arma::mat& M_prime, int j);


arma::mat vi_iter_1(const int I, const arma::mat& current_M, const arma::cube& pi, 
                    const std::vector<std::vector<arma::cube>>& p,arma::vec& eta, 
                    const int C, const int Q, const Rcpp::IntegerVector& K_q, 
                    const double alpha, const arma::vec& beta, 
                    const arma::mat& contingency_table, 
                    const int batch_size, std::mt19937& g);



Rcpp::List VCMC_aggregate(const arma::mat& M_0, const double epsilon, const int I,
                          const arma::cube& pi, 
                          const std::vector<std::vector<arma::cube>>& p,
                          arma::vec& eta, const int C, const int Q, 
                          const Rcpp::IntegerVector& K_q, const double alpha, 
                          const arma::vec& beta, const arma::mat& contingency_table,
                          const int max_iter, const int batch_size, 
                          std::string& path_results, 
                          const Rcpp::Nullable<int> seed = R_NilValue);

#endif //VCMC_AGGREGATE_H