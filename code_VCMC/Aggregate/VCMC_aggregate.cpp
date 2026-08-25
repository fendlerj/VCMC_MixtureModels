#include"VCMC_aggregate.h"

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]


void write_results(std::string& path_results, int n_iter, double ELBO_curr, 
                   arma::mat& M_curr, double execution_time){
  std::ofstream out(path_results, std::fstream::app);
  out << "iter " << n_iter << " - ELBO " << ELBO_curr << std::endl;
  out << "Iteration executed in " << execution_time << " seconds\n"<< std::endl;
  out << "Current M : " << std::endl;
  out << M_curr << std::endl;
}


Rcpp::IntegerVector select_elements(Rcpp::IntegerVector x, 
                                    Rcpp::IntegerVector indices) {
  int n = indices.size();
  Rcpp::IntegerVector result(n);
  
  for (int i = 0; i < n; i++) {
    result[i] = x[indices[i]];
  }
  
  return result;
}

Rcpp::IntegerVector shuffle_integers(Rcpp::IntegerVector& x, std::mt19937& g) {
  std::shuffle(x.begin(), x.end(), g);
  return x;
}

double esp_ELBO(const arma::mat& M, const arma::mat& pi_i, 
                const std::vector<arma::cube>& p_i, const int C, const int Q, 
                const Rcpp::IntegerVector& K_q, const double alpha, 
                const arma::mat& contingency_table, const arma::vec& beta){
  
  double res = 0.;
  
  arma::vec M_0 = M.col(0);
  int n_cols = contingency_table.n_cols;

  std::vector<double> M0_dot_pi(C);
  for (unsigned int c = 0; c < C; c++) {
    M0_dot_pi[c] = arma::dot(M_0, pi_i.row(c));
  }

  for(int n = 0; n < contingency_table.n_rows; n++){
    double sub_res = contingency_table(n, n_cols - 1);
    double sub_sum = 0.;
    for (unsigned int c = 0; c < C; c++){
      double sub_prod = 1.;
      for (unsigned int q = 0; q< Q; q++){
        const arma::vec& selection = p_i[q].tube(contingency_table(n,q),c);
        sub_prod *= arma::sum(M.col(c + 1)%selection); //In this case,t his is faster than arma::dot
      }
      sub_sum += M0_dot_pi[c]*sub_prod;
    }
    if(sub_sum >0){
      sub_res *= log(sub_sum);
      res += sub_res;
    }
  }

  for(unsigned int c = 0; c < C; c++){
    double prod = M0_dot_pi[c];
    if(prod >0 ){
      res += (alpha - 1)*std::log(prod);
    }
  }

  for(unsigned int q = 0; q < Q; q++){
    for(unsigned int k = 0; k < K_q(q); k++){
      for(unsigned int c = 0; c < C; c ++){
        const arma::cube& p_i_q = p_i[q];
        const arma::vec& selection = p_i_q.tube(k, c);
        res += (beta(q) - 1)*std::log(dot(M.col(c+1), selection));
      }
    }
  }
  return res;
}
  
double ELBO(const arma::mat& M, const int I, const arma::cube& pi, 
            const std::vector<std::vector<arma::cube>>& p, const int C, 
            const int Q, const Rcpp::IntegerVector& K_q, const double alpha, 
            const arma::vec& beta, const arma::mat& contingency_table){
  double res = 0.;
  int S = M.n_rows;
  const arma::mat& mu = M.cols(1, M.n_cols-1);
  const int sum_K_q = sum(K_q);
  #pragma omp parallel for
  for (int s = 0 ; s < S ; s++){
    res += (pow(M(s,0),(C))) * pow(prod(mu.row(s)),sum_K_q)/((double)S);
  }
  #pragma omp parallel for
  for(int i = 0 ; i < I ; i++){
    const arma::mat& pi_i = pi.row(i);
    const std::vector<arma::cube>& p_i = p[i];
    res += esp_ELBO(M, pi_i, p_i, C, Q, K_q, alpha, contingency_table, beta)/((double)I);
  }
  return res;
}


arma::mat gradient_descent_lambda(const arma::vec eta, const arma::mat& M_n, 
                                  const arma::cube& pi, 
                                  const std::vector<std::vector<arma::cube>>& p, 
                                  const int C, const int Q, 
                                  const Rcpp::IntegerVector& K_q, 
                                  const double alpha, const arma::vec& beta, 
                                  const arma::mat& contingency_table,
                                  const Rcpp::IntegerVector& batch_indices_shuffled){
  const int S = M_n.n_rows;
  arma::mat M_prime = M_n;
  const arma::mat& mu = M_n.cols(1, M_n.n_cols-1);
  const arma::vec& M_n_0 = M_n.col(0);
  const int sum_K_q = sum(K_q);
  const int size_batch = batch_indices_shuffled.size();
  
  arma::vec grad = arma::zeros<arma::vec>(S);
  
  #pragma omp parallel for
  for (int t = 0; t < S; t++){
    grad(t) = (C * pow(M_n(t,0), (C-1))) * pow(prod(mu.row(t)), sum_K_q) / ((double)S);
  }
  
  for (const int& i : batch_indices_shuffled){
    const arma::mat& pi_i = pi.row(i);
    for(int c = 0; c < C; c++){
      double dot_val = dot(M_n_0, pi_i.row(c));
      if(dot_val > 0){
        double factor = (alpha - 1) / (dot_val * size_batch);
        for(int t = 0; t < S; t++) {
          grad(t) += pi_i(c, t) * factor;
        }
      }
    }
  }
  
  int n_cols = contingency_table.n_cols;
  #pragma omp parallel for 
  for(int n = 0; n < contingency_table.n_rows; n++){
    double contingency_value = contingency_table(n, n_cols - 1);
    arma::vec sub_grad_t = arma::zeros<arma::vec>(S);
    for (const int& i : batch_indices_shuffled){
      double denom = 0.;
      std::vector<double> sub_prod_c(C, 1.0);
      const arma::mat& pi_i = pi.row(i);
      const std::vector<arma::cube>& p_i = p[i];
      for (int c = 0; c < C; c++){
        const arma::vec& M_n_c = M_n.col(c + 1);
        double sub_prod = 1.;
        for (int q = 0; q < Q; q++){
          const arma::vec& selection = p_i[q].tube(contingency_table(n, q),c);
          sub_prod *= arma::sum(M_n_c%selection);
        }
        sub_prod_c[c] = sub_prod;
        denom += dot(M_n_0, pi_i.row(c)) * sub_prod;
      }
      if (denom > 0){
        double inv_denom = 1.0 / denom;
        for (int c = 0; c < C; c++){
          double factor = sub_prod_c[c] * inv_denom;
          for(int t = 0; t < S; t++) {
            sub_grad_t(t) += pi_i(c, t) * factor;
          }
        }
      }
    }
    grad += (sub_grad_t * contingency_value) / ((double)size_batch);
  }
  M_prime.col(0) = M_n.col(0) + eta(0) * grad;
  return M_prime;
}

arma::mat gradient_descent_mu_d(const int d, const arma::vec eta, 
                                const arma::mat& M_n, const arma::cube& pi, 
                                const std::vector<std::vector<arma::cube>>& p, 
                                const int C, const int Q, 
                                const Rcpp::IntegerVector& K_q, 
                                const double alpha, const arma::vec& beta, 
                                const arma::mat& contingency_table,
                                const Rcpp::IntegerVector& batch_indices_shuffled){
  const int S = M_n.n_rows;
  arma::mat M_prime = M_n ;
  const arma::vec K_q_vec_m1 = Rcpp::as<arma::vec>(K_q) - 1;
  const arma::vec& M_n_0 = M_n.col(0);
  const int sum_K_q = sum(K_q);
  const int size_batch = batch_indices_shuffled.size();
  arma::vec grad = arma::zeros<arma::vec>(S);
  double sub_prod ;
  
  #pragma omp parallel for 
  for (int t = 0; t < S; t++){
    sub_prod = 1.;
    for (unsigned int c = 0; c < C; c++){
      if(c != d){
        sub_prod *= M_n(t,(c + 1));
      }
    }
    grad(t) = (pow(M_n(t,0),C) *sum_K_q* pow(M_n(t,(d + 1)), (sum_K_q - 1)) * pow(sub_prod,sum_K_q) )/((double)S);
  }

  for (const int& i : batch_indices_shuffled){
    const arma::mat& pi_i = pi.row(i);
    const std::vector<arma::cube>& p_i = p[i];
    for(unsigned int q = 0; q < Q; q++){
      const arma::cube& p_i_q = p_i[q];
      for(unsigned int k = 0; k < K_q(q); k++){
        const arma::vec& s = p_i_q.tube(k, d);
        double factor = (beta(q) - 1)/((double)dot(M_n.col(d+1),s)*size_batch);
        for(int t = 0; t < S; t++) {
          grad(t) += p_i_q(k, d, t) * factor;
        }
      }
    }
  }
  
  
  int n_cols = contingency_table.n_cols;
  #pragma omp parallel for 
  for(int n = 0; n < contingency_table.n_rows; n++){
    double contingency_value = contingency_table(n, n_cols - 1);
    arma::vec sub_grad_t = arma::zeros<arma::vec>(S);
    for (const int& i : batch_indices_shuffled){
      double denom = 0.;
      std::vector<double> sub_prod_c(C, 1.0);
      const arma::mat& pi_i = pi.row(i);
      const std::vector<arma::cube>& p_i = p[i];
      for (int c = 0; c < C; c++){
        const arma::vec& M_n_c = M_n.col(c + 1);
        double sub_prod = 1.;
        for (int q = 0; q < Q; q++){
          const arma::vec& selection = p_i[q].tube(contingency_table(n, q),c);
          sub_prod *= arma::sum(M_n_c%selection);
        }
        sub_prod_c[c] = sub_prod;
        denom += dot(M_n_0, pi_i.row(c)) * sub_prod;
      }
      if (denom > 0){
        double inv_denom = 1.0 / denom;
        arma::vec sub_prod_t = arma::zeros<arma::vec>(S);
        const arma::vec& M_n_d = M_n.col(d + 1);
        const arma::rowvec& pi_i_d = pi_i.row(d);
        for(int q1 = 0; q1 < Q; q1 ++){
          const arma::vec& selection = p_i[q1].tube(contingency_table(n, q1),d);
          double factor = sub_prod_c[d]*inv_denom/((double)arma::sum(M_n_d%selection));
          for(int t = 0; t < S; t++) {
            sub_grad_t(t) *= p_i[q1](contingency_table(n, q1),d, t)*factor;
          }
        }
        sub_grad_t *= dot(M_n_0,pi_i_d);
      }
    }
    grad += (sub_grad_t * contingency_value) / ((double)size_batch);
  }
  M_prime.col(d + 1) = M_n.col(d + 1) + eta(d + 1)*grad ; // +eta*grad because --eta*grad
  return M_prime ;
}

double find_rho(arma::vec& u){
  double rho = 0.;
  const arma::vec& cum_sum = arma::cumsum(u);
  for(unsigned int j = 0; j < u.n_elem; j++){
    double value = 0;
    value = u(j) + (1 - cum_sum(j))/((double)j+1);
    if (value >0.){rho = j;}
  }
  return rho;
}
    
arma::mat projection(arma::mat& M_prime, int j){
  arma::vec y = M_prime.col(j);
  arma::vec u = sort(y, "descend");
  double rho = find_rho(u);
  const arma::vec& cum_sum = arma::cumsum(u);
  double lambda = (1. - cum_sum(rho))/((double)rho + 1);
  for(int i = 0; i < y.n_elem; i++){
    y(i) = std::max(0., (y(i) + lambda));
  }
  M_prime.col(j) = y;
  return M_prime ;
}
    
    
arma::mat vi_iter_1(const int I, const arma::mat& current_M, const arma::cube& pi, 
                    const std::vector<std::vector<arma::cube>>& p, arma::vec& eta, 
                    const int C, const int Q, const Rcpp::IntegerVector& K_q, 
                    const double alpha, const arma::vec& beta, 
                    const arma::mat& contingency_table, const int batch_size, 
                    std::mt19937& g){
  //Define a permutation de 1,..,I
  Rcpp::IntegerVector sigma = Rcpp::seq(0, I-1);
  sigma = shuffle_integers(sigma, g);
  arma::mat new_M = current_M ;
  arma::mat M_prime = current_M ;
  arma::mat projected_M = current_M ;
  arma::vec count_rejection = arma::vec(eta.n_elem, arma::fill::zeros);
  Rcpp::IntegerVector batch_indices = Rcpp::seq(0, batch_size -1);
  Rcpp::IntegerVector batch_indices_shuffled = select_elements(sigma, batch_indices);
  M_prime = gradient_descent_lambda(eta, new_M, pi,
                                    p, C, Q, K_q, alpha, beta,
                                    contingency_table, batch_indices_shuffled);
  projected_M = projection(M_prime, 0);

  for(int d = 0; d < C; d++){
    M_prime = gradient_descent_mu_d(d, eta, new_M, pi,
                                    p, C, Q, K_q, alpha, beta,
                                    contingency_table, batch_indices_shuffled);
    projected_M = projection(M_prime, d + 1);
    new_M = projected_M;
  }
  return new_M ;
}



// [[Rcpp::export("VCMC_aggregate")]]
Rcpp::List VCMC_aggregate(const arma::mat& M_0, const double epsilon, const int I,
                          const arma::cube& pi,
                          const std::vector<std::vector<arma::cube>>& p,
                          arma::vec& eta, const int C, const int Q, 
                          const Rcpp::IntegerVector& K_q, const double alpha, 
                          const arma::vec& beta, const arma::mat& contingency_table,
                          const int max_iter, const int batch_size, 
                          std::string& path_results, const Rcpp::Nullable<int> seed){
  
  //Initialisation of random number generator
  std::mt19937 g;

  if (seed.isNotNull()) {
    g.seed(Rcpp::as<int>(seed));
  } else {
    std::random_device rd;
    g.seed(rd());
  }

  double diff_ELBO = 2 * epsilon ;
  arma::mat M_curr = M_0 ;
  arma::mat M_backup = M_curr ;
  int n_backward = 0;
  double ELBO_curr = ELBO(M_0, I, pi, p, C, Q, K_q, alpha, beta, contingency_table) ;
  double ELBO_old = ELBO_curr;
  int n_iter = 1;
  std::cout << "ELBO start : " << ELBO_curr << std::endl;
  while ((std::abs(diff_ELBO) > epsilon) & (n_iter <= max_iter) & (n_backward < 2)){
    auto start = std::chrono::high_resolution_clock::now();
    M_curr = vi_iter_1(I, M_curr, pi, p, eta, C, Q, K_q, alpha, beta,
                       contingency_table, batch_size, g);
    auto end = std::chrono::high_resolution_clock::now();
    if(n_iter % 10 == 0){
      ELBO_curr = ELBO(M_curr, I, pi, p, C, Q, K_q, alpha, beta, contingency_table);
      diff_ELBO = ELBO_old - ELBO_curr ;
      if(diff_ELBO >  0){
        M_curr = M_backup ;
        ELBO_curr = ELBO_old ;
        diff_ELBO = 2 *epsilon ;
        n_backward +=1;
        std::cout << "Positive difference of ELBO between the two latest iterations - set a smaller gradient descent step size" << std::endl;
      }else{
        M_backup = M_curr ;
        n_backward = 0;
        ELBO_old = ELBO_curr;
      }
      std::cout << "iter " << n_iter << " - ELBO " << ELBO_curr << std::endl;
      std::chrono::duration<double> elapsed = end - start;
      std::cout << "Iteration executed in " << elapsed.count() << " seconds\n"<< std::endl;
      std::cout << "Current M : " << std::endl;
      std::cout << M_curr << std::endl;
      write_results(path_results, n_iter, ELBO_curr, M_curr, elapsed.count());
    }
    n_iter += 1;
  }
  std::cout << "number of iterations " << (n_iter - 1) << " - ELBO " << ELBO_curr << std::endl;
  return Rcpp::List::create(
    Rcpp::Named("M") = M_curr,
    Rcpp::Named("ELBO") = ELBO_curr
  );
}