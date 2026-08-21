#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
#include"../Apply/MCMC.h"
using namespace Rcpp;
using namespace arma;
using namespace std;


uvec seq(int x, int y){
  uvec res(y- x + 1);
  for (int i = 0; i < (y-x +1); i ++){
    res(i) = x + i;
  }
  return res ;
}


// [[Rcpp::export]]
mat compute_cost_matrix_1it(list<mat> list_p_s1, list<mat> list_p_s2, int C_1, int C_2, int n_param){
  mat cost_matrix(C_1,C_2);
  for(int c_m = 0; c_m < C_1; c_m++){
    vec theta_m(n_param);
    int i_m = 0;
    for(uword i = 0; i < list_p_s1.size(); i ++){
      mat p1 = list_p_s1.front();
      list_p_s1.pop_front() ;
      uvec col_sel = seq(i_m, i_m + p1.n_rows - 1);
      theta_m(col_sel) = p1.col(c_m) ;
      i_m += p1.n_rows;
      list_p_s1.push_back(p1);
    }
    for(int c_w = 0; c_w < C_2; c_w++){
      vec theta_w(n_param);
      int i_w = 0;
      for(uword i = 0; i < list_p_s2.size(); i ++){
        mat p2 = list_p_s2.front();
        list_p_s2.pop_front() ;
        uvec col_sel = seq(i_w, i_w + p2.n_rows - 1);
        theta_w(col_sel) = p2.col(c_w) ;
        i_w += p2.n_rows;
        list_p_s2.push_back(p2);
      }
      cost_matrix(c_m, c_w) = pow(norm(theta_m - theta_w, 2),2) ;
    }
  }
  return cost_matrix;
}


// [[Rcpp::export]]
mat compute_cost_matrix_mean_param(mat mean_p_s1, mat mean_p_s2, int C, int n_param){
  mat cost_matrix(C,C);
  for(int c_m = 0; c_m < C; c_m++){
    for(int c_w = 0; c_w < C; c_w++){
      cost_matrix(c_m, c_w) = pow(norm(mean_p_s1.row(c_m) - mean_p_s2.row(c_w), 2),2) ;
    }
  }
  return cost_matrix;
}

/ [[Rcpp::export("compute_P_ij_t_Cpp")]]
double compute_P_ij_t(int j, arma::vec& X_i, arma::mat& pi_star, std::vector<arma::cube>& p_star, int t){
  int C = pi_star.n_cols ;
  double denom = 0. ;
  double num = 0. ;
  for(int c = 0; c < C; c++){
    double prod = 1. ;
    for(int q = 0; q < X_i.n_elem; q++){
      prod = prod*p_star[q](X_i(q) -1, c, t) ;
    }
    denom +=  pi_star(t, c)*prod ;
    if(c == j){
      num = pi_star(t, c)*prod ;
    }
  }
  return num/denom ;
}

// [[Rcpp::export("compute_P_t_Cpp")]]
arma::mat compute_P_t(arma::mat& X, arma::mat& pi_star, std::vector<arma::cube>& p_star, int t){
  arma::mat P_t(X.n_rows, pi_star.n_cols) ;
  for(int i = 0; i < P_t.n_rows; i++){
    arma::vec X_i = X.row(i).t() ;
    for(int j = 0; j < P_t.n_cols; j++){
      P_t(i,j) = compute_P_ij_t(j, X_i, pi_star, p_star, t) ;
    }
  }
  return P_t ;
}


// [[Rcpp::export("compute_Q_Cpp")]]
arma::mat compute_Q(arma::mat& X, arma::mat& pi_star, std::vector<arma::cube>& p_star){
  int Tmax = pi_star.n_rows ;
  arma::mat Q(X.n_rows, pi_star.n_cols) ;
  for(int t = 0; t < Tmax; t++){
    Q = Q +  compute_P_t(X, pi_star, p_star, t) ;
  }
  Q = Q/((double) Tmax) ;
  return Q ;
}


double compute_cost_matrix_KL_jl(int j, int l, arma::mat& X, arma::mat& E_pi, std::vector<arma::cube>& p_1, std::vector<arma::cube>& p_2){
  int Tmax = E_pi.n_rows ;
  int n = X.n_rows ;
  double res = 0;
  for(int i = 0; i < n; i++){
    arma::vec X_i = X.row(i).t() ;
    for(int t = 0; t < Tmax; t++){
      res += compute_P_ij_t(l, X_i, E_pi, p_2, t)*std::log(compute_P_ij_t(l, X_i, E_pi, p_2, t)/compute_P_ij_t(j, X_i, E_pi, p_1, t)) ;
    }
  }
  return res/((double) Tmax) ;
}

// [[Rcpp::export("compute_cost_matrix_KL_Cpp")]]
arma::mat compute_cost_matrix_KL(arma::mat& X, arma::mat& E_pi, std::vector<arma::cube>& p_1, std::vector<arma::cube>& p_2){
  int Cmax = E_pi.n_cols ;
  arma::mat cost_mat(Cmax, Cmax) ;
  for(int j = 0; j < Cmax; j++){
    for(int l = 0; l < Cmax; l++){
      cost_mat(j,l) = compute_cost_matrix_KL_jl(j, l, X, E_pi, p_1, p_2) ;
    }
  }
  return cost_mat ;
}


