rm(list = ls())

library(Rcpp)
library(RcppArmadillo)
library(RcppHungarian)
library(foreach)
library(doParallel)
library(doRNG)
library(sparcl)
library(cluster)
library(MCMCpack)
library(igraph)

seed <- 1234
set.seed(seed)


source("./code_VCMC/Aggregate/functions_shards_matching.R")
###Comment on parallel computation

#set working directory
setwd(".")

path.data <- "./data/"

#Step 0: import data
list.X <- foreach(sh = 1:S,.options.RNG=2)%do%{
  X <- as.matrix(read.csv(paste0(path.data, "/data_shard", sh, ".csv"))[,-1])
}

true.C <- foreach(sh = 1:S,.options.RNG=2)%do%{
  C <- as.matrix(read.csv(paste0(path.data, "/Cshard", sh, ".csv"))[,-1])
}


# path.res.MCMC <- paste0("./res_MCMC/")
# if(!dir.exists(file.path(path.res.MCMC))){
#   dir.create(file.path(path.res.MCMC))
# }


#Step 1:apply

##Define MCMC parameters
S <- 4 #number of shards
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
                                prior_param_p, list.X[[sh]], C_max, S, seed, thin, n_burnin)
}

##Identify optimal parition
estimated.partitions <- foreach(sh = 1:S,.options.RNG=2, .packages = c("sparcl", "Rcpp", "cluster"))%do%{#%dorng%{
  sourceCpp('./code_VCMC/Apply/Post_processing.cpp', rebuild = T)
  source("./code_VCMC/Apply/function_postprocessing.R")
  sim.mat <- compute_similarity_matrix(local_posteriors[[sh]]$Chain1$C)
  estimatedC <- identify.partition.opt(sim.mat, C_max)
}

##Post process chains
K_q <- apply(sapply(list.X, function(df){apply(df, 2, max)}), 1, max)#identify the number of modalities per covariates

chains.p.postprocessed <- foreach(sh = 1:S,.options.RNG=2, .packages = c("Rcpp"))%do%{#%dorng%{
  source("./code_VCMC/Apply/function_postprocessing.R")
  chain.p.pp <- check_all_modalities(K_q, 
                                     post.process.chain.p(K_q, (n_iter - n_burnin)%/%thin, 
                                                          0, 1, estimated.partitions[[sh]], 
                                                          local_posteriors[[sh]]$Chain1, 
                                                          list.X[[sh]]),
                                    list.X[[sh]])
}#This takes a few minutes...

#Step 2: cluster matching

##Hungarian cluster matching

###Define the reference shard to perform the matching
shard_ref <- which(sapply(estimated.partitions, max) == 
                     max(sapply(estimated.partitions, max)))[1]

res_ref_p <- chains.p.postprocessed[[shard_ref]]
part_ref <- estimated.partitions[[shard_ref]]
X_ref <- list.X[[shard_ref]]
median_ref_p <- lapply(res_ref_p, function(x){return(apply(x, c(1,2), median))})

###Hungarian matching
matchings.Hungarian <- foreach(sh = 1:S,.options.RNG=2, .packages = c("Rcpp"))%do%{#%dorng%{
  sourceCpp("./code_VCMC/Aggregate/functions_shards_matching.cpp")
  source("./code_VCMC/Aggregate/functions_shards_matching.R")
  matching.H <- match_Hungarian(lapply(res_ref_p, function(x){return(apply(x, c(1,2), median))}), 
                                chains.p.postprocessed[[sh]], max(part_ref) , dim(list.X[[sh]])[2], 
                                sum(K_q), 
                                dim(chains.p.postprocessed[[sh]][[1]])[3], 1, K_q)                                                                                                                                                            
}

matchings.Hungarian <- lapply(matchings.Hungarian, function(df){apply(df, 1, mode_row)})

###Get final partiton
estimated.C.hungarian <- foreach(sh = 1:S,.options.RNG=2, .packages = c("Rcpp"), .combine = c)%do%{
    local.C <- order(matchings.Hungarian[[sh]])[estimated.partitions[[sh]]]
}

##Minimum divergence cluster matching

matchings.MD <- match_MD(chains.p.postprocessed, list.X, (n_iter - n_burnin)%/%thin,
                         prior_param_p)
###Get final partiton
estimated.C.MD <- foreach(sh = 1:S,.options.RNG=2, .packages = c("Rcpp"), .combine = c)%do%{
  local.C <- order(matchings.MD[[sh]][,2])[estimated.partitions[[sh]]]
}


##Ball cluster matching
median.chains.p <- do.call(function(...) Map(cbind, ...), 
                           foreach(sh = 1:S,.options.RNG=2)%do%{
                                median.p.estimated <- lapply(chains.p.postprocessed[[sh]], 
                                                             function(m){apply(m, c(1,2), median)})
                            }
                           )



equivalent.clust.ball <- match_Ball(median.chains.p, 
                                    rep(seq_along(estimated.partitions), sapply(estimated.partitions, max)), 
                                    sapply(list.X, nrow))


nodes.ball <- as.character(c(1:length(equivalent.clust.Ball)))
edges.ball <- data.frame(from = as.character(rep(seq_along(equivalent.clust.ball), lengths(equivalent.clust.ball))),
                         to = as.character(unlist(equivalent.clust.ball)))
graph.ball <- graph_from_data_frame(edges.ball, vertices = nodes.ball, directed = FALSE)
components.class.ball <- components(graph.ball)

###Get final partiton
estimated.C.ball <- unlist(Map(function(st, en, sh) {
  components.class.ball$membership[st:en][sh]
  }, c(1, head(cumsum(sapply(estimated.partitions, max)), -1) + 1), 
  cumsum(sapply(estimated.partitions, max)), estimated.partitions))
  
  
############################################################24/08/2026 -- to finish
#Step 3: VCMC

##Define VCMC parameters

epsilon <- 0.1 ##
I <- n.iter%/%thin                                                                                                                      
eta  <- c(0.01, rep(0.01, n.clust))                                                                                                    
alpha <- 1/2                                                                                                                           
beta <- rep(1/2, 10)                                                                                                                                                                                                                                                        


##Format chains for VCMC
n.clust.per.shard <- c(length(unique(comp$membership[1:max(S.parts[[1]])])),
                       length(unique(comp$membership[(max(S.parts[[1]]) + 1):(max(S.parts[[1]]) + max(S.parts[[2]]))])),
                       length(unique(comp$membership[(max(S.parts[[1]]) + max(S.parts[[2]]) + 1):(max(S.parts[[1]]) + max(S.parts[[2]]) + max(S.parts[[3]]))])),
                       length(unique(comp$membership[(max(S.parts[[1]]) + max(S.parts[[2]]) + max(S.parts[[3]]) + 1):(max(S.parts[[1]]) + max(S.parts[[2]]) + max(S.parts[[3]]) + max(S.parts[[4]]))]))
)

cube_pi <- prepare_chain_pi_VCMC()



list_list_cube_p <- prepare_chain_p_for_VCMC()


##Create contingency matrix
create_contingency_table <- function(list_X){                                                                                          
  contingency_mat <- data.frame(matrix(c(0,0,0), nrow = 1, ncol = 3))                                                                  
  for(i in c(1:length(list_X))){                                                                                                         
    X <- list_X[[i]]                                                                                                                     
    for(n in c(1:nrow(X))){                                                                                                                
      var_2_n <- X[n, which(K_q == 2)] - 1                                                                                                 
      var_3_n <- X[n, which(K_q == 3)] - 1                                                                                                 
      var_2_n_converted <- paste(var_2_n, collapse = "")                                                                                   
      var_3_n_converted <- paste(var_3_n, collapse = "")                                                                                   
      if(nrow(contingency_mat[contingency_mat$X1 == var_2_n_converted & contingency_mat$X2 == var_3_n_converted,]) == 0){                    
        contingency_mat[nrow(contingency_mat) + 1,] <- c(var_2_n_converted, var_3_n_converted, 1)                                          
      }                                                                                                                                    
      else{                                                                                                                                  
        contingency_mat$X3[contingency_mat$X1 == var_2_n_converted & contingency_mat$X2 == var_3_n_converted] <-                               
          as.integer(contingency_mat$X3[contingency_mat$X1 == var_2_n_converted & contingency_mat$X2 == var_3_n_converted]) + 1            
      }                                                                                                                                  
    }                                                                                                                                  
  }                                                                                                                                    
  return(contingency_mat[-1,])                                                                                                       
}


cont <- create_contingency_table(X)  

create_data_for_cpp <- function(contingency_mat, n_var){                                                                               
  contingency_mat_cpp <- data.frame(matrix(rep(0, nrow(contingency_mat)*(n_var + 1)), nrow = nrow(contingency_mat), ncol = (n_var + 1)))                                                                                                                                                                                                                                                                         
  for(n in c(1:nrow(contingency_mat))){                                                                                                  
    vec_2n <- as.integer(strsplit(contingency_mat$X1[n], "")[[1]])                                                                       
    vec_3n <- as.integer(strsplit(contingency_mat$X2[n], "")[[1]])                                                                       
    contingency_mat_cpp[n,] <- c(vec_2n, vec_3n, contingency_mat$X3[n])                                                                
  }                                                                                                                                                                                                                                                                         
  return(contingency_mat_cpp)                                                                                                        
}   

cont_cpp <- create_data_for_cpp(cont, 10)                                                                                                                                                                                                                                 
for(c in c(1:ncol(cont_cpp))){
  cont_cpp[,c] <- as.numeric(cont_cpp[,c])
}

#The variable in cont_cpp are not in the same order as in X. They must be reordered                                                  
#Order of the variables in cont_cpp : les k_2 variables a deux modalites puis les k_3 variables a trois modalite                     
temp <- cont_cpp                                                                                                                     
cont_cpp[,2] <- temp[,5]                                                                                                             
cont_cpp[,3] <- temp[,6]                                                                                                             
cont_cpp[,4] <- temp[,2]                                                                                                             
cont_cpp[,5] <- temp[,7]                                                                                                             
cont_cpp[,6] <- temp[,3]                                                                                                             
cont_cpp[,7] <- temp[,8]                                                                                                             
cont_cpp[,8] <- temp[,9]                                                                                                             
cont_cpp[,9] <- temp[,10]                                                                                                            
cont_cpp[,10] <- temp[,4]     

##draw starting points for VCMC
M_0 <-matrix(rep(1/S, (n.clust + 1)*S), nrow = S)        

##Run VCMC

VI_weights <- variational_algorithm_batch_2_data_rep2(M_0, epsilon, I, cube_pi, list_list_cube_p,                                                                                            
                                                      eta, n.clust, Q, K_q, alpha, beta, as.matrix(cont_cpp),                                                                                
                                                      max_iter, I/20,  
                                                      paste0(path.res.MCMC, "/monitor_algo", as.character(n.simu), ".csv"))$M

##Get chain pi
aggregation_weights_pi <- VI_weights[,1]
chain.pi <- apply(cube_pi, c(1,2), function(vec){vec %*%aggregation_weights_pi})

##Get chain p
aggregation_weights_p <- t(VI_weights[,-1])

list_chain_p_it <- lapply(list_list_cube_p, function(l_it){
  lapply(l_it, function(l){apply(sweep(l, MARGIN = c(2, 3), STATS = aggregation_weights_p, FUN = "*"),c(1,2), sum)})})


chain.p <- lapply(transpose(list_chain_p_it), function(x) {
  simplify2array(x)
})
