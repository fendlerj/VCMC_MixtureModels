rm(list = ls())

# Required packages
packages <- c("Rcpp", "RcppArmadillo", "RcppHungarian", "foreach", "doParallel", 
              "doRNG", "sparcl", "cluster", "MCMCpack")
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
setwd("/Users/julie/Library/CloudStorage/OneDrive-UniversityofCambridge/Documents/Large_scale_MCMC/GitHub_code")

#load files 
sourceCpp("./code_SIGN/Step2/MCMC_function.cpp")
source("./code_SIGN/Step1/function_postprocessing.R")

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



#Step 1: loacl MCMC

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
  sourceCpp("./code_SIGN/Step1/MCMC_function.cpp")
  res_MCMC <- run_MCMC_function_step1(n_chain, n_iter, prior_param_pi, 
                                prior_param_p, list_X[[sh]], C_max, S, seed, thin, n_burnin)
}

##Identify optimal parition
local_partitions <- foreach(sh = 1:S,.options.RNG=2, .packages = c("sparcl", "Rcpp", "cluster"))%do%{#%dorng%{
  sourceCpp('./code_SIGN/Step1/Post_processing.cpp', rebuild = T)
  source("./code_SIGN/Step1/function_postprocessing.R")
  sim_mat <- compute_similarity_matrix(local_posteriors[[sh]]$Chain1$C)
  estimatedC <- identify_partition_opt(sim_mat, C_max)
}

##Post process chains
K_q <- apply(sapply(list_X, function(df){apply(df, 2, max)}), 1, max)#identify the number of modalities per covariates

chains_p_postprocessed <- foreach(sh = 1:S,.options.RNG=2, .packages = c("Rcpp"))%do%{#%dorng%{
  source("./code_SIGN/Step1/function_postprocessing.R")
  chain_p_pp <- check_all_modalities(K_q, 
                                     post_process_chain_p(K_q, (n_iter - n_burnin)%/%thin, 
                                                          0, 1, local_partitions[[sh]], 
                                                          local_posteriors[[sh]]$Chain1, 
                                                          list_X[[sh]]),
                                     list_X[[sh]])
}#This takes a few minutes...


#Step 2: global MCMC

#Compute contingency matrix for each variable and each local cluster for SIGN
# By convention, -1 means the modality does not exist for the variable 
n_clusters <- array(-1, dim = c(length(K_q),max(K_q),
                                sum(unlist(lapply(local_partitions, max)))))
clust_index <- c(0,cumsum(unlist(lapply(local_partitions, max))))
for(sh in (1:S)){
  for(c in (1:lapply(local_partitions, max)[[sh]])){
    for(q in (1:length(K_q))){
      for(k_q in (1:K_q[q])){
        n_clusters[q, k_q, c + clust_index[sh]] = 
          sum(list_X[[sh]][local_partitions[[sh]] == c, q] == k_q)
      }
    }
  }
}


####Run SIGN
n_chain_step2 <- 1
n_iter_step2 <- 75000
n_burnin_step2 <- 25000
thin_step2 <- 5

res_MCMC <- run_MCMC_function_step2(n_chain_step2, n_iter_step2, prior_param_pi, 
                              prior_param_p, clust_index[length(clust_index)], 
                              n_clusters, 1234, thin_step2, n_burnin_step2)

######Identify optimal partition from MCMC output 
sim_mat_step2 <- compute_similarity_matrix(res_MCMC$Chain1$C)
estimated_C_step2 <- identify_partition_opt(sim_mat_step2, min(ncol(sim_mat_step2) - 1, 20))

estimated_C_final <- unlist(mapply(
  function(start, end, part) estimated_C_step2[start:end][part],
  c(1, head(cumsum(sapply(local_partitions, max)), -1) + 1), 
  cumsum(sapply(local_partitions, max)), local_partitions,
  SIMPLIFY = FALSE
), use.names = FALSE)


#table(estimated_C_final, unlist(true_C))

######## Chain pi post processing
chain_pi <- post_process_chain_pi_SIGN((n_iter - n_burnin)%/%thin, 0, 1,
                                       estimated_C_step2, res_MCMC$Chain1)


####### Chain p postprocessing
chain_p <- post_process_chain_p_SIGN(K_q , (n_iter - n_burnin)%/%thin, 0, 1,
                                estimated_C_step2, res_MCMC$Chain1)


