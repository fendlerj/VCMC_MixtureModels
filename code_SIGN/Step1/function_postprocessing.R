identify_partition_opt <- function(sim_mat, C_max){
  sil <- rep(0, C_max)
  for(k in c(2:C_max)){
    print(k)
    pam_result <- pam(1 - as.matrix(sim_mat), k = k, diss = TRUE)
    sil[k] <- pam_result$silinfo$avg.width
  }
  
  plot(sil)
  
  k_opt <- which(max(sil) == sil)
  return(pam(1 - as.matrix(sim_mat), k = k_opt, diss = TRUE)$clustering)
}

check_all_modalities <- function(K.q, chain.p, X){
  for(q in c(1:length(chain.p))){
    if(K.q[q] > dim(chain.p[[q]])[1]){
      cat("missing modalities for variable number", q, "\n")
      missing.mod <- c(1:K.q[q])[!(c(1:K.q[q]) %in% unique(X[,q]))]
      d <- dim(chain.p[[q]])
      new_chain.p.q <- array(10^(-10), dim = c(d[1] + length(missing.mod), d[2], d[3]))
      new_chain.p.q[-missing.mod,,] <- chain.p[[q]]
      chain.p[[q]] <- new_chain.p.q
    }
  }
  return(chain.p)
}

post_process_chain_p_SIGN <- function(K.q, n.iter, n.burnin, step , partition, 
                                      res){
  list.p.post.processed <- list() 
  index <- 1
  Q <- length(res) - 2
  for(var.num in c(1:Q)){
    K.q.var.num <- dim(res[[var.num  + 1]])[1]
    chain.p.postprocessed.var.num <- array(0, dim = c(K.q.var.num, max(partition), (n.iter - n.burnin)/step))
    for(mod.num in c(1:K.q.var.num)){
      chain.p.postprocessed <- matrix(0, (n.iter - n.burnin)/step, max(partition)) 
      for (iter in seq((n.burnin + 1), n.iter, step)){
        for (indiv in c(1:nrow(res$C))){
          chain.p.postprocessed [(iter - n.burnin - 1)/step + 1, partition[indiv]] <- chain.p.postprocessed[(iter - n.burnin - 1)/step + 1, partition[indiv]] + 
            res[[1 + var.num]][mod.num, res$C[indiv,iter],iter]
        }
      }
      for (c in c(1:max(partition))){
        chain.p.postprocessed[,c] <- chain.p.postprocessed[,c]/sum(partition == c)
        chain.p.postprocessed.var.num[mod.num, ,] <- t(chain.p.postprocessed)
      }
    }
    list.p.post.processed[[var.num]] <- chain.p.postprocessed.var.num
    index = index + partition
  }
  return(list.p.post.processed)
}


post_process_chain_pi_SIGN <- function(n.iter, n.burnin, step , partition, res){
  mat.pi.post.processed <- matrix(0, ncol = length(unique(partition)), nrow = floor((n.iter - n.burnin)/step))
  for (iter in seq((n.burnin + 1), n.iter, step)){
    value_it <- rep(0, length(unique(partition)))
    factorCit <- as.factor(res$C[,iter])
    levels(factorCit) <- as.character(c(1:length(value_it)))
    for(c in unique(partition)){
      weights <- summary(factorCit[partition  == c])[summary(factorCit)>0]/summary(factorCit)[summary(factorCit)>0]
      value_it[c] <- sum(res$pi[as.numeric(names(weights)),iter]*weights)
    }
    value_it <- value_it + (1 - sum(value_it))/length(value_it)
    mat.pi.post.processed[iter, ] <- value_it
  }
  return(mat.pi.post.processed)
}


compute_K_q <- function(list.X){
  return(apply(matrix(unlist(lapply(list.X, function(x){return(apply(x, 2, max))})), nrow = 4, byrow = T), 2, max))
}



