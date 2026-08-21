sourceCpp("./function_match_shards.cpp")



########## Match minimum divergence 
update.p.star <- function(list.chain.p.star, list.chain.p, mat.permutation, inv.weights){
  list.chain.p.star.updated <- list()
  
  Q <- length(list.chain.p.star)
  
  match_p_q_d_it <- function(chain_p_q_d_it, vec_matching){
    if(sum(vec_matching == 0)>0){
      vec_matching[vec_matching == 0] <- max(vec_matching) + 1
    }
    return(chain_p_q_d_it[vec_matching])
  }
  
  inv.weights.updated <- inv.weights
  
  inv.weights.updated[mat.permutation[((mat.permutation[,1]!= 0)&(mat.permutation[,2]!= 0)),1]] <- (inv.weights.updated[mat.permutation[((mat.permutation[,1]!= 0)&(mat.permutation[,2]!= 0)),1]] + 1)
  inv.weights.updated <- c(inv.weights.updated, rep(1, sum(mat.permutation[,1] == 0)))
  
  weights.p.star <- inv.weights.updated
  weights.p.star[c(1:length(inv.weights))] <- inv.weights/inv.weights.updated[c(1:length(inv.weights))]
  weights.p.star[mat.permutation[((mat.permutation[,2]== 0)),1]] <- 1
  weights.p.star[ which(mat.permutation[,1]== 0)] <- 0
  
  weights.p.to.match <- 1/inv.weights.updated
  # weights.p.to.match[mat.permutation[((mat.permutation[,2]== 0)),1]] <- 0
  weights.p.to.match[which(mat.permutation[,2]== 0)] <- 0
  
  for(p in c(1:Q)){
    chain_p <- array(0, dim = c(dim(list.chain.p.star[[p]])[1], nrow(mat.permutation), dim(list.chain.p.star[[p]])[3]))
    for(d in c(1:dim(chain_p)[1])){
      chain_p[d,,] <- chain_p[d,,] + sweep(apply(list.chain.p.star[[p]][d,,], 2, match_p_q_d_it, vec_matching = mat.permutation[,1]), 1, weights.p.star, "*" )
      chain_p[d,,] <- chain_p[d,,] + sweep(apply(list.chain.p[[p]][d,,], 2, match_p_q_d_it, vec_matching = mat.permutation[,2]), 1, weights.p.to.match, "*" )
    }
    list.chain.p.star.updated[[p]] <- chain_p
  }
  return(list(list.chain.p.star.updated, inv.weights.updated))
}


enhance.chain.p <- function(list.chain.p, C.max, Q, prior.param.p){
  list.chain.p.enhanced <- list()
  for(var.num in c(1:Q)){
    chain.p.var.num <- list.chain.p[[var.num]]
    chain.p.var.num.enhanced <- array(0., dim = c(nrow(chain.p.var.num), C.max, dim(chain.p.var.num)[3]))
    for(l in c(1:dim(chain.p.var.num)[3])){
      draws.dirichlet <- t(rdirichlet(C.max - ncol(chain.p.var.num), rep(prior.param.p, nrow(chain.p.var.num))))
      chain.p.var.num.enhanced[,,l] <- cbind(chain.p.var.num[,,l], draws.dirichlet)
    }
    list.chain.p.enhanced[[var.num]] <- chain.p.var.num.enhanced
  }
  return(list.chain.p.enhanced)
}


match_MD <- function(list.chain.p.postprocessed,
                                         list.X, n.iter, prior.param.p){
  list.match <- list()
  chain.p.star <-list.chain.p.postprocessed[[1]]
  C_max <- dim(chain.p.star[[1]])[2] + 1
  nb.clust.p.star <- C_max - 1
  inv.weights <- rep(1, C_max -1)
  
  Q <- length(chain.p.star)
  
  list.match[[1]] <- matrix(rep(c(1:(C_max - 1)), 2), ncol = 2)
  
  S <- length(list.X)
  
  for (s in c(2:S)){
    cat("Shard :", s, "\n")
    chain.p.post.process <- list.chain.p.postprocessed[[s]]
    
    if(dim(chain.p.post.process[[1]])[2] >= C_max){
      C_max <- dim(chain.p.post.process[[1]])[2] + 1
    }
    if(dim(chain.p.post.process[[1]])[2] < C_max){
      chain.p.to.match <- enhance.chain.p(chain.p.post.process, C_max, Q, prior.param.p)
    }
    if(dim(chain.p.star[[1]])[2] < C_max){
      chain.p.star <- enhance.chain.p(chain.p.star, C_max, Q, prior.param.p)
    }
    ####KL
    #compute cost matrix
    cat("Computing cost matrix..........", "\n")
    cost.mat <- compute_cost_matrix_KL_Cpp(list.X[[s]],
                                           matrix(1/C_max, n.iter, C_max), 
                                           chain.p.star,
                                           chain.p.to.match)
    if(!all(is.finite(cost.mat))){
      cat("Impossible values in the cost matrix... the algorithm is likely to be stuck in a infinite loop!")
    }
    
    #use hungarian algorithm
    cat("Identifying optimal permutation..........", "\n")
    HungarianSolution <- HungarianSolver(cost.mat)
    vec.cost <- rep(0, nrow(HungarianSolution$pairs)) 
    for(j in c(1:nrow(HungarianSolution$pairs))){
      vec.cost[j] <- round(HungarianSolver(cost.mat[-HungarianSolution$pairs[j,1],-HungarianSolution$pairs[j,2]])$cost)
    }
    plot(c(HungarianSolution$cost,vec.cost), col = "red", xaxt = "n")
    axis(1, at = 1:(1 +length(vec.cost)), 
         labels = c("cost", apply(HungarianSolution$pairs, 1,
                                  function(x){return(paste(as.character(x[1]),as.character(x[2]), 
                                                           sep = " - "))})))
    
    clusters_in_prior <- ((HungarianSolution$pairs[,1] > nb.clust.p.star) & (HungarianSolution$pairs[,2] > dim(chain.p.post.process[[1]])[2]))
    match <- HungarianSolution$pairs[!clusters_in_prior,]
    
    #Remove the cluster that are not matching
    #Two clusters are not matching if removing them decrese more teh cost than removing two clusters 
    #drawn in the prior 
    if (sum(vec.cost[!clusters_in_prior] <= vec.cost[clusters_in_prior])>0){
      match <- match[!(vec.cost[!clusters_in_prior] <= vec.cost[clusters_in_prior]), ]
      for(index.pairs in which(vec.cost <= vec.cost[clusters_in_prior])){
        if (HungarianSolution$pairs[index.pairs, 1] <= nb.clust.p.star){
          match <- rbind(match, c(HungarianSolution$pairs[index.pairs, 1], 0))
        }
        if (HungarianSolution$pairs[index.pairs, 2] <= dim(chain.p.post.process[[1]])[2]){
          match <- rbind(match, c(0, HungarianSolution$pairs[index.pairs, 2]))
        }
      }
    }
    #Identify clusters that are matching with clusters drawn from the prior distribution
    if(dim(chain.p.post.process[[1]])[2] < nb.clust.p.star){
      for (index in c((dim(chain.p.post.process[[1]])[2] + 1):(dim(chain.p.to.match[[1]])[2]))){
        match[which(match[,2] == index),2] <- 0
      }
    }
    
    if(nb.clust.p.star < dim(chain.p.post.process[[1]])[2]){
      for (index in c((nb.clust.p.star + 1): dim(chain.p.star[[1]])[2])){
        match[which(match[,1] == index),1] <- 0
      }
    }
    
    match[match == C_max] <- 0
    
    match[match[,1] == 0, 1] <- Inf
    match <- match[order(match[,1]),]
    match[match[,1] == Inf, 1] <- 0
    
    cat("Updating p star..........", "\n")
    res.update.p.star <- update.p.star(chain.p.star, chain.p.to.match,
                                       match, inv.weights) 
    chain.p.star <- res.update.p.star[[1]]
    inv.weights <- res.update.p.star[[2]]
    nb.clust.p.star <- dim(chain.p.star[[1]])[2]
    C_max <- nb.clust.p.star +1
    list.match[[s]] <- match
  }
  return(list.match)
}


########## match Ball

dist_euclidienne <- function(list_mat_p, i, j){
  return(sqrt(sum(unlist(lapply(list_mat_p, function(mat){return(sum((mat[-nrow(mat),i] - mat[-nrow(mat),j])**2))})))))
  #As the sum of the mat row = 1, the last row of the mat is not accounted for is the calculus of the distance
}

match_Ball <- function(list_mat_p, shards_belongings_for_clusters, vec_n_shard){
  #Merge procedure
  n_atoms<- ncol(list_mat_p[[1]])
  atoms <- c(1:n_atoms)
  vec_merging <- vector("list", n_atoms)
  for(j in c(1:n_atoms)){
    vec_dist <- rep(Inf, n_atoms)
    for(i in c(1:n_atoms)){
      if(i != j){
        vec_dist[i] <- dist_euclidienne(list_mat_p, i, j)
      }
      #cat(vec_dist, "\n")
    }
    rate_n <- (log(vec_n_shard[shards_belongings_for_clusters[j]])/vec_n_shard[shards_belongings_for_clusters[j]])**(1/4)
    #where n_shard is the number of indiv in the shard where cluster j
    #was inferred. For justification of this value, see Guha, Ho and Nguyen (2021)
    if(min(vec_dist) < rate_n){ #0.40 2*rate_n
      vec_merging[[j]] <- c(which(vec_dist < rate_n),j)
    }else{
      cat("cluster ", j, "not merged - min dist", min(vec_dist),"\n")
    }
  }
  return(vec_merging)
  return(vec_merging)
}



######### match Hungarian 

match_1_it_Hungarian <- function(list_p_ref, list_p_it_shard, nb_clust_ref, nb_clust_it, n_param){
  cost_matrix <- compute_cost_matrix_1it(list_p_ref, list_p_it_shard, nb_clust_ref, nb_clust_it, n_param)
  Hung_opt <- HungarianSolver(cost_matrix)
  return(Hung_opt$pairs[,2])
}

match_Hungarian <- function(list_p_ref, res_chain, nb_clust_ref, n_p, n_param, n_iter_last, n_iter_start, K_q){
  n_iter <- n_iter_last - n_iter_start + 1
  list_matching <- array(rep(0, nb_clust_ref*n_iter), c(nb_clust_ref,n_iter))
  for(it in c(n_iter_start:n_iter_last)){
    list_p_it <- list()
    for (p in c(1:n_p)){
      list_p_it[[p]] <- res_chain[[p + 1]][,,it]
      if (is.null(nrow(res_chain[[p + 1]][,,it]))){
        list_p_it[[p]] <- rbind(list_p_it[[p]], matrix(rep(0, K_q[p] - 1), ncol = max(res_chain[[n_p + 2]][,it])))
      }
      else {
        if((nrow(res_chain[[p + 1]][,,it]) < K_q[p]) ) {
          list_p_it[[p]] <- rbind(list_p_it[[p]], matrix(rep(0, K_q[p] - nrow(res_chain[[p + 1]][,,it])), ncol = ncol(list_p_it[[p]])))
        }
      }  
    }
    nb_clust_it <- max(res_chain$C[,it])
    if(nb_clust_ref < nb_clust_it){
      print("Warning : nb_clust_ref < nb_clust_it for it") 
      print(it)
    }
    list_matching[,it] <- match_1_it_1_Hungarian(list_p_ref, list_p_it, nb_clust_ref, nb_clust_it, n_param)
  }
  return(list_matching)
}



# match_Hungarian2 <- function(list_p_ref, res_chain_p, nb_clust_ref, n_p, n_param, n_iter_last, n_iter_start, K_q){
#   n_iter <- n_iter_last - n_iter_start + 1
#   list_matching <- array(rep(0, nb_clust_ref*n_iter), c(nb_clust_ref,n_iter))
#   for(it in c(n_iter_start:n_iter_last)){
#     list_p_it <- list()
#     for (p in c(1:n_p)){
#       list_p_it[[p]] <- res_chain_p[[p]][,,it]
#       if (is.null(nrow(res_chain_p[[p]][,,it]))){
#         list_p_it[[p]] <- rbind(list_p_it[[p]], matrix(rep(0, K_q[p] - 1), ncol = dim(res_chain_p[[1]])[2]))
#       }
#       else {
#         if((nrow(res_chain_p[[p]][,,it]) < K_q[p]) ) {
#           list_p_it[[p]] <- rbind(list_p_it[[p]], matrix(rep(0, K_q[p] - nrow(res_chain_p[[p]][,,it])), ncol = ncol(list_p_it[[p]])))
#         }
#       }  
#     }
#     nb_clust_it <- dim(res_chain_p[[1]])[2]
#     if(nb_clust_ref < nb_clust_it){
#       print("Warning : nb_clust_ref < nb_clust_it for it") 
#       print(it)
#     }
#     list_matching[,it] <- match_1_it_1_Hungarian(list_p_ref, list_p_it, nb_clust_ref, nb_clust_it, n_param)
#   }
#   return(list_matching)
# }
# 

swap_empty_clusters_it <- function(chain, it, C_max){
  new_chain <- chain
  clust <- c()
  for(c in c(1:C_max)){
    clust <- c(clust, sum(new_chain$C[, it] == c))
  }
  i_first_zero <- 1
  while((i_first_zero <= C_max) & (clust[i_first_zero] >0)){
    i_first_zero = i_first_zero + 1
  }
  if( i_first_zero < C_max){
    i_last_pos <- C_max
    while((i_last_pos >= 1) & (clust[i_last_pos] ==0)){
      i_last_pos = i_last_pos - 1
    }
    while(i_first_zero < i_last_pos){
      new_chain$C[new_chain$C[,it] == i_last_pos, it] = i_first_zero
      temp_pi = new_chain$pi[i_first_zero, it]
      new_chain$pi[i_first_zero, it] = new_chain$pi[i_last_pos, it]
      new_chain$pi[i_last_pos, it] = temp_pi
      for(q in c(1:Q)){
        temp_p <- new_chain[[q+1]][,i_first_zero,it]
        new_chain[[q+1]][,i_first_zero,it] <- new_chain[[q+1]][,i_last_pos,it]
        new_chain[[q+1]][,i_last_pos,it] <- temp_p
      }
      temp_clust <- clust[i_first_zero]
      clust[i_first_zero] <- clust[i_last_pos]
      clust[i_last_pos] <- temp_clust
      while((i_first_zero <= C_max) & (clust[i_first_zero] >0)){
        i_first_zero = i_first_zero + 1
      }
      while((i_last_pos >= 1) & (clust[i_last_pos] ==0)){
        i_last_pos = i_last_pos - 1
      }
    }
  }
  return(new_chain)
}


mode_row <- function(x) {
  ux <- unique(x)
  ux[which.max(tabulate(match(x, ux)))]
}

