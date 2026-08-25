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


###Comment on parallel computation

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


path.data <- "./data/"
path.res.aggregate <- "./res/"

if(!dir.exists(file.path(path.res.aggregate))){
  dir.create(file.path(path.res.aggregate))
}

S <- 4 #number of shards

#Step 0: import data
list.X <- foreach(sh = 1:S,.options.RNG=2)%do%{
  X <- as.matrix(read.csv(paste0(path.data, "/data_shard", sh, ".csv"))[,-1])
}

true.C <- foreach(sh = 1:S,.options.RNG=2)%do%{
  C <- as.matrix(read.csv(paste0(path.data, "/Cshard", sh, ".csv"))[,-1])
}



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

#table(estimated.C.hungarian, unlist(true.C))

##Minimum divergence cluster matching

matchings.MD <- match_MD(chains.p.postprocessed, list.X, (n_iter - n_burnin)%/%thin,
                         prior_param_p)
###Get final partiton
estimated.C.MD <- foreach(sh = 1:S,.options.RNG=2, .packages = c("Rcpp"), .combine = c)%do%{
  local.C <- order(matchings.MD[[sh]])[estimated.partitions[[sh]]]
}

#table(estimated.C.MD, unlist(true.C))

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


nodes.ball <- as.character(c(1:length(equivalent.clust.ball)))
edges.ball <- data.frame(from = as.character(rep(seq_along(equivalent.clust.ball), lengths(equivalent.clust.ball))),
                         to = as.character(unlist(equivalent.clust.ball)))
graph.ball <- graph_from_data_frame(edges.ball, vertices = nodes.ball, directed = FALSE)
components.class.ball <- components(graph.ball)

matchings.ball <- lapply(c(1:S), function(sh){order(components.class.ball$membership[c(1, head(cumsum(sapply(estimated.partitions, max)), -1) + 1)[sh]:
                                         cumsum(sapply(estimated.partitions, max))[sh]])})

###Get final partiton
estimated.C.ball <- foreach(sh = 1:S,.options.RNG=2, .packages = c("Rcpp"), .combine = c)%do%{
  local.C <- order(matchings.ball[[sh]])[estimated.partitions[[sh]]]
}

#table(estimated.C.ball, unlist(true.C))
############################################################24/08/2026 -- to finish
#Step 3: VCMC

##select a matching for inference
matchings.selected <- matchings.ball

##Define VCMC parameters

epsilon <- 0.1 ##stop criterion
I <- (n_iter - n_burnin)%/%thin #Number of points in a chain
batch_size <- 200 #Number of points per size of the stochastic gradient descent (must be smaller than I)
eta  <- c(0.001, rep(0.001, max(sapply(matchings.selected, length)))) #step size gradient descent (must stay small)                                                                             
alpha <- prior_param_pi                                                                                                                         
beta <- rep(prior_param_p, 10)                                                                                                                                                                                                                                                        
max_iter <- 10 #maximum number of iterations
n.starting.points <- 50

##Format chains for VCMC 
cube_pi <- prepare_chain_pi_for_VCMC((n_iter - n_burnin)%/%thin, 1, S, 
                                          matchings.selected, local_posteriors, 
                                          estimated.partitions)


list_list_cube_p <- prepare_chain_p_for_VCMC((n_iter - n_burnin)%/%thin, 1, S, 
                                              matchings.selected, local_posteriors, 
                                              estimated.partitions, K_q, prior_param_p)


##Create contingency matrix

local.contingency.matrices <- foreach(sh = 1:S,.options.RNG=2, .packages = c("dplyr"))%do%{
  cont.mat <- data.frame(list.X[[sh]]) %>%
  count(across(everything()), name = "count")
}

global.contingency.matrix <- local.contingency.matrices %>%
  bind_rows() %>%
  group_by(across(-count)) %>%
  summarise(count = sum(count), .groups = "drop")

global.contingency.matrix[,-ncol(global.contingency.matrix)] <- global.contingency.matrix[,-ncol(global.contingency.matrix)] - 1

##draw starting points for VCMC
list.M0.starts <- draw_LHS_starting_points(n.starting.points, S,  
                                           max(sapply(matchings.selected, length)))     

##Run VCMC

res_VCMC_multiple_sp <- foreach(sp = 1:n.starting.points,.options.RNG=2, .packages = c("Rcpp"))%do%{#%dorng%{
    sourceCpp("./code_VCMC/Aggregate/VCMC_aggregate.cpp")
    VCMC_aggregate(list.M0.starts[[sp]], epsilon, I, cube_pi, 
                               list_list_cube_p, eta,  
                               max(sapply(matchings.selected, length)), length(K_q), 
                               K_q, alpha, beta, 
                               as.matrix(global.contingency.matrix), max_iter, 
                               batch_size, paste0(path.res.aggregate, 
                                                  "/monitor_algo.csv"), seed = 1
                               )
  
}

sp_to_keep <- which.max(sapply(res_VCMC_multiple_sp, '[[', 2))
aggregattion_weights <- res_VCMC_multiple_sp[[sp_to_keep]]$M 

##Get chain pi
aggregation_weights_pi <- aggregattion_weights[,1]
chain.pi.final <- apply(cube_pi, c(1,2), function(vec){vec %*%aggregation_weights_pi})

##Get chain p
aggregation_weights_p <- t(aggregattion_weights[,-1])

list_chain_p_it <- lapply(list_list_cube_p, function(l_it){
  lapply(l_it, function(l){apply(sweep(l, MARGIN = c(2, 3), STATS = aggregation_weights_p, FUN = "*"),c(1,2), sum)})})


chain.p.final <- lapply(t(list_chain_p_it), function(x) {
  simplify2array(x)
})
