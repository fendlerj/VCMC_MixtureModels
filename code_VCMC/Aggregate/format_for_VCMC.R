
prepare_chain_pi_for_VCMC_ball <- function(n.iter, thin, n.clust, S){
  cube_pi <-array(rep(0, ((n.iter)%/%thin)*n.clust*S), dim = c((n.iter%/%thin), n.clust, S))                                            
  for(s in c(1:4)){    
    if(s == 1){
      match <- comp$membership[1:n.clust.per.shard[1]]
    }else{
      match <-  comp$membership[(sum(n.clust.per.shard[1:(s-1)])+1):sum(n.clust.per.shard[1:s])]
    }
    res <- list.chains[[s]]$Chain1   
    part <- list.local.partition[[s]]
    it_idx <- 1
    for(it in seq(1,n.iter,thin)){
      value_it <- rep(0, n.clust)
      factorCit <- as.factor(res$C[,it])
      for(c in unique(match)){
        weights <- summary(factorCit[part %in% which(match == c)])[summary(factorCit)>0]/summary(factorCit)[summary(factorCit)>0]
        value_it[c] <- sum(res$pi[as.numeric(names(weights)),it]*weights)
      }
      #Empty clusters have a tiny weight so the total weights is equally split across all clusters so the estimated weights sum to 1
      value_it <- value_it + (1 - sum(value_it))/length(value_it)
      cube_pi[it_idx, ,s] <- value_it
      it_idx <- it_idx + 1
    }
  }
  return(cube_pi)
}

prepare_chain_p_VCMC_ball <- function(){
  list_list_cube_p <- list()  
  it_idx <- 1
  for(it in c(1:(n.iter%/%thin))){ 
    p_var <- list()                                                                                                                      
    for(q in c(1:Q)){    
      p_1var <- array(rep(0,K_q[q]*n.clust*S),dim = c(K_q[q], n.clust, S))                                                                     
      for(s in c(1:4)){    
        res.postproc <- S.chain.p.postprocess[[s]]                                                                                                                 
        if(s == 1){
          match <- comp$membership[1:n.clust.per.shard[1]]
        }else{
          match <-  comp$membership[(sum(n.clust.per.shard[1:(s-1)])+1):sum(n.clust.per.shard[1:s])]
        }                                                                                                             
        value_it <- array(NA, dim= c(dim(res.postproc[[q]])[1], n.clust))
        for(c in unique(match)){
          if(length(which(match == c)) == 1){
            value_it[,c] <- res.postproc[[q]][,which(match == c),it]
          }else{
            weights <- table(estimatedC[estimatedC == which(match %in% c)])/sum(table(estimatedC[estimatedC == which(match %in% c)]))
            value_it[,c] <- apply(res.postproc[[q]][,which(match %in% c),it], 1, weighted.mean, w = weights)
          }
        }
        if (length(unique(match)) < n.clust){
          empty.clust <- (1:n.clust)[!((1:n.clust)%in%unique(match))]
          value_it[,empty.clust] <- t(rdirichlet(length(empty.clust), rep(prior.param.p , nrow(value_it))))                   
        }                                                                                                                                  
        p_1var[,,s] <- value_it                                                                                                                                                                                                                                                        
      }                                                                                                                                    
      p_var[[q]] <- p_1var                                                                                                               
    }                                                                                                                                    
    list_list_cube_p[[it_idx]] <- p_var
    it_idx <- it_idx + 1
  }
  return(list_list_cube_p)
}