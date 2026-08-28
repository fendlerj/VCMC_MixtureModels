rm(list = ls())


# Required packages
packages <- c("Rcpp", "RcppArmadillo", "RcppHungarian", "foreach", "doParallel", 
              "doRNG", "sparcl", "cluster", "MCMCpack", "igraph", "R.utils")
# Install packages not yet installed
installed_packages <- packages %in% rownames(installed.packages())
if (any(installed_packages == FALSE)) {
  install.packages(packages[!installed_packages])
}
# Load packages
invisible(lapply(packages, library, character.only = TRUE))


seed <- 1234
set.seed(seed)


# ##Comment on parallel computation: Some of the functions implemented in C++ take
# advantage of parallel computation. Additional parallel computation can be added 
# in the main R file by replacing %do% with %dorng% in the foreach loop. However, 
# the number of required cores must be adjusted so it does not conflict with the 
# parallel processing in C++. Desktop computers and laptops are often not powerful 
# enough to handle this kind of dual parallelism. Nevertheless, this approach 
# could significantly accelerate inference when run on High-Performance Computers 
# (HPCs).


#Set cores for parallel computation
num_cores <- detectCores() - 1
cl <- makeCluster(num_cores)
registerDoParallel(cl)

#set working directory
setwd(".")

#load files 
source("./code_VCMC/Aggregate/functions_shards_matching.R")
source("./code_VCMC/Aggregate/format_for_VCMC.R")
source("./code_VCMC/Aggregate/draw_starts_from_LHS.R")


path_data <- "./data/"
path_res_aggregate <- "./res/"

if(!dir.exists(file.path(path_res_aggregate))){
  dir.create(file.path(path_res_aggregate))
}

S <- 4 #number of shards

#Step 0: import data
list_X <- foreach(sh = 1:S,.options.RNG=2)%do%{
  X <- as.matrix(read.csv(paste0(path_data, "/data_shard", sh, ".csv"))[,-1])
}

true_C <- foreach(sh = 1:S,.options.RNG=2)%do%{
  C <- as.matrix(read.csv(paste0(path_data, "/Cshard", sh, ".csv"))[,-1])
}
#Comment: The truth of C is known for simulated datasets only and serves as a 
#way of assessing the model performance. In real data aplications, the goal is 
#to infer this latent variable.


#Step 1:apply

##Define MCMC parameters
n_chain <- 1 #number of MCMC chains 
n_iter <- 75000 #total number of MCMC iterations
n_burnin <- 25000 #number of MCMC iterations to discard (will not be saved in the results)
thin <- 5 #MCMC iterations thin
prior_param_pi <- 1/2 #parameter of the prior distribution on pi that is a symetric dirichlet distribution
prior_param_p <- 1/2 #parameter of the prior distribution on p that is a symetric dirichlet distribution
C_max <- 10 #Number of components of the overfitted mixture model


##Run MCMC
local_posteriors<-foreach(sh = 1:S,.options.RNG=2, .packages = c("sparcl", "Rcpp"))%do%{#%dorng%{
  sourceCpp("./code_VCMC/Apply/MCMC_function.cpp")
  res_MCMC <- run_MCMC_function(n_chain, n_iter, prior_param_pi, 
                                prior_param_p, list_X[[sh]], C_max, S, seed, thin, n_burnin)
}

##Identify optimal parition
local_partitions <- foreach(sh = 1:S,.options.RNG=2, .packages = c("sparcl", "Rcpp", "cluster"))%do%{#%dorng%{
  sourceCpp('./code_VCMC/Apply/Post_processing.cpp', rebuild = T)
  source("./code_VCMC/Apply/function_postprocessing.R")
  sim_mat <- compute_similarity_matrix(local_posteriors[[sh]]$Chain1$C)
  estimatedC <- identify_partition_opt(sim_mat, C_max)
}

##Post process chains
K_q <- apply(sapply(list_X, function(df){apply(df, 2, max)}), 1, max)#identify the number of modalities per covariates

chains_p_postprocessed <- foreach(sh = 1:S,.options.RNG=2, .packages = c("Rcpp"))%do%{#%dorng%{
  source("./code_VCMC/Apply/function_postprocessing.R")
  chain_p_pp <- check_all_modalities(K_q, 
                                     post_process_chain_p(K_q, (n_iter - n_burnin)%/%thin, 
                                                          0, 1, local_partitions[[sh]], 
                                                          local_posteriors[[sh]]$Chain1, 
                                                          list_X[[sh]]),
                                    list_X[[sh]])
}#This takes a few minutes...

#Step 2: cluster matching

##Hungarian cluster matching

###Define the reference shard to perform the matching
shard_ref <- which(sapply(local_partitions, max) == 
                     max(sapply(local_partitions, max)))[1]

res_ref_p <- chains_p_postprocessed[[shard_ref]]
part_ref <- local_partitions[[shard_ref]]
X_ref <- list_X[[shard_ref]]
median_ref_p <- lapply(res_ref_p, function(x){return(apply(x, c(1,2), median))})

###Hungarian matching
matchings_Hungarian <- foreach(sh = 1:S,.options.RNG=2, .packages = c("Rcpp"))%do%{#%dorng%{
  sourceCpp("./code_VCMC/Aggregate/functions_shards_matching.cpp")
  source("./code_VCMC/Aggregate/functions_shards_matching.R")
  matching.H <- match_Hungarian(lapply(res_ref_p, function(x){return(apply(x, c(1,2), median))}), 
                                chains_p_postprocessed[[sh]], max(part_ref) , dim(list_X[[sh]])[2], 
                                sum(K_q), 
                                dim(chains_p_postprocessed[[sh]][[1]])[3], 1, K_q)                                                                                                                                                            
}

matchings_Hungarian <- lapply(matchings_Hungarian, function(df){apply(df, 1, mode_row)})

###Get final partiton
estimated_C_hungarian <- foreach(sh = 1:S,.options.RNG=2, .packages = c("Rcpp"), .combine = c)%do%{
    local_matching <- matchings_Hungarian[[sh]]
    local_matching[local_matching == 0] <- Inf
    local_C <- order(local_matching)[local_partitions[[sh]]]
}

#table(estimated_C_hungarian, unlist(true_C))

##Minimum divergence cluster matching

matchings_MD <- match_MD(chains_p_postprocessed, list_X, (n_iter - n_burnin)%/%thin,
                         prior_param_p)
###Get final partiton
estimated_C_MD <- foreach(sh = 1:S,.options.RNG=2, .packages = c("Rcpp"), .combine = c)%do%{
  local_matching <- matchings_MD[[sh]]
  local_matching[local_matching == 0] <- Inf
  local_C <- order(local_matching)[local_partitions[[sh]]]
}

#table(estimated_C_MD, unlist(true_C))

##Ball cluster matching
median_chains_p <- do.call(function(...) Map(cbind, ...), 
                           foreach(sh = 1:S,.options.RNG=2)%do%{
                                median_p_estimated <- lapply(chains_p_postprocessed[[sh]], 
                                                             function(m){apply(m, c(1,2), median)})
                            }
                           )


equivalent_clust_ball <- match_Ball(median_chains_p, 
                                    rep(seq_along(local_partitions), sapply(local_partitions, max)), 
                                    sapply(list_X, nrow))


nodes_ball <- as.character(c(1:length(equivalent_clust_ball)))
edges_ball <- data.frame(from = as.character(rep(seq_along(equivalent_clust_ball), lengths(equivalent_clust_ball))),
                         to = as.character(unlist(equivalent_clust_ball)))
graph_ball <- graph_from_data_frame(edges_ball, vertices = nodes_ball, directed = FALSE)
components_class_ball <- components(graph_ball)

matchings_ball <- lapply(c(1:S), 
                         function(sh){v <- components_class_ball$membership[c(1, head(cumsum(sapply(local_partitions, max)), -1) + 1)[sh]:
                                         cumsum(sapply(local_partitions, max))[sh]];
                                      clust.not.missing <- c(1:max(v))[(c(1:max(v)) %in% v)]
                                      if(length(clust.not.missing) < max(v) ){
                                        res <- integer(max(v))
                                        res[clust.not.missing] <- order(v)}else{res <- order(v)}
                         return(res)})

###Get final partiton
estimated_C_ball <- foreach(sh = 1:S,.options.RNG=2, .packages = c("Rcpp"), .combine = c)%do%{
  local_matching <- matchings_ball[[sh]]
  local_matching[local_matching == 0] <- Inf
  local_C <- order(local_matching)[local_partitions[[sh]]]
}

#table(estimated_C_ball, unlist(true_C))
############################################################24/08/2026 -- to finish
#Step 3: VCMC

##select a matching for inference
matchings_selected <- matchings_ball

##Define VCMC parameters

epsilon <- 0.1 ##stop criterion
I <- (n_iter - n_burnin)%/%thin #Number of points in a chain
batch_size <- 200 #Number of points per size of the stochastic gradient descent (must be smaller than I)
eta  <- c(0.001, rep(0.001, max(sapply(matchings_selected, length)))) #step size gradient descent (must stay small)                                                                             
alpha <- prior_param_pi                                                                                                                         
beta <- rep(prior_param_p, 10)                                                                                                                                                                                                                                                        
max_iter <- 10 #maximum number of iterations
n_starting_points <- 50

##Format chains for VCMC 
cube_pi <- prepare_chain_pi_for_VCMC((n_iter - n_burnin)%/%thin, 1, S, 
                                          matchings_selected, local_posteriors, 
                                          local_partitions)


list_list_cube_p <- prepare_chain_p_for_VCMC((n_iter - n_burnin)%/%thin, 1, S, 
                                              matchings_selected, local_posteriors, 
                                              local_partitions, K_q, prior_param_p)


##Create contingency matrix
local_contingency_matrices <- foreach(sh = 1:S,.options.RNG=2, .packages = c("dplyr"))%do%{
  cont.mat <- data.frame(list_X[[sh]]) %>%
  count(across(everything()), name = "count")
}

global_contingency_matrix <- local_contingency_matrices %>%
  bind_rows() %>%
  group_by(across(-count)) %>%
  summarise(count = sum(count), .groups = "drop")

global_contingency_matrix[,-ncol(global_contingency_matrix)] <- global_contingency_matrix[,-ncol(global_contingency_matrix)] - 1

##draw starting points for VCMC
list_M0_starts <- draw_LHS_starting_points(n_starting_points, S,  
                                           max(sapply(matchings_selected, length)))     

##Run VCMC

res_VCMC_multiple_sp <- foreach(sp = 1:n_starting_points,.options.RNG=2, .packages = c("Rcpp"))%do%{#%dorng%{
    sourceCpp("./code_VCMC/Aggregate/VCMC_aggregate.cpp")
    VCMC_aggregate(list_M0_starts[[sp]], epsilon, I, cube_pi, 
                               list_list_cube_p, eta,  
                               max(sapply(matchings_selected, length)), length(K_q), 
                               K_q, alpha, beta, 
                               as.matrix(global_contingency_matrix), max_iter, 
                               batch_size, paste0(path_res_aggregate, 
                                                  "/monitor_algo.csv"), seed = 1
                               )
  
}

sp_to_keep <- which.max(sapply(res_VCMC_multiple_sp, '[[', 2))
aggregattion_weights <- res_VCMC_multiple_sp[[sp_to_keep]]$M 

##Get chain pi
aggregation_weights_pi <- aggregattion_weights[,1]
chain_pi_final <- apply(cube_pi, c(1,2), function(vec){vec %*%aggregation_weights_pi})

##Get chain p
aggregation_weights_p <- t(aggregattion_weights[,-1])

list_chain_p_it <- lapply(list_list_cube_p, function(l_it){
  lapply(l_it, function(l){apply(sweep(l, MARGIN = c(2, 3), STATS = aggregation_weights_p, FUN = "*"),c(1,2), sum)})})


chain_p_final <- lapply(t(list_chain_p_it), function(x) {
  simplify2array(x)
})
