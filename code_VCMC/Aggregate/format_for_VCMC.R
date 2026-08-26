
prepare_chain_pi_for_VCMC <- function(n.iter, thin, S, list.matchings, 
                                           list.chains, list.local.partition){
  
  n.clust <- max(sapply(list.matchings, length))
  cube.pi <-array(rep(0, ((n.iter)%/%thin)*n.clust*S), dim = c((n.iter%/%thin), n.clust, S))      
  
  for(sh in c(1:4)){    
    match <- list.matchings[[sh]]
    match[match == 0] <- Inf
    match <- order(match)
    res <- list.chains[[sh]]$Chain1   
    part <- list.local.partition[[sh]]
    it.idx <- 1
    for(it in seq(1, n.iter, thin)){
      value.it <- rep(0, n.clust)
      factorCit <- as.factor(res$C[,it])
      for(c in unique(list.matchings[[sh]])){
        weights <- summary(factorCit[part %in% which(match == c)])[summary(factorCit)>0]/summary(factorCit)[summary(factorCit)>0]
        value.it[c] <- sum(res$pi[as.numeric(names(weights)),it]*weights)
      }
      # Empty clusters have a small weight so the total weights after postprocessing is not 1
      # To avoid problems, the missing weights is equally split across all clusters so the estimated weights sum to 1
      value.it <- value.it + (1 - sum(value.it))/length(value.it)
      cube.pi[it.idx, ,sh] <- value.it
      it.idx <- it.idx + 1
    }
  }
  return(cube.pi)
}

prepare_chain_p_for_VCMC <- function(n.iter, thin, S, list.matchings, 
                                      list.chains, list.local.partition, K.q, 
                                      prior.param.p){
 
  n.clust <- max(sapply(list.matchings, length))
  Q <- length(K.q) 
  
  list.list.cube.p <- list()  
  it.idx <- 1
  
  for(it in c(1:(n.iter%/%thin))){ 
    p.var <- list()                                                                                                                      
    for(q in c(1:Q)){    
      p.1var <- array(rep(0,K.q[q]*n.clust*S),dim = c(K.q[q], n.clust, S))                                                                     
      for(s in c(1:4)){    
        res <- list.chains[[s]]$Chain1                                                                                                                 
        match <- list.matchings[[sh]]
        match[match == 0] <- Inf
        match <- order(match)                                                                                                 
        value.it <- array(NA, dim= c(dim(res[[q + 1]])[1], n.clust))
        part <- list.local.partition[[sh]]
        for(c in unique(list.matchings[[sh]])){
          if(length(which(match == c)) == 1){
            value.it[,c] <- res[[q + 1]][,which(match == c),it]
          }else{
            weights <- table(part[part == which(match %in% c)])/sum(table(part[part == which(match %in% c)]))
            value.it[,c] <- apply(res[[q + 1]][,which(match %in% c),it], 1, weighted.mean, w = weights)
          }
        }
        if (length(unique(match)) < n.clust){
          empty.clust <- (1:n.clust)[!((1:n.clust)%in%unique(match))]
          value.it[,empty.clust] <- t(rdirichlet(length(empty.clust), rep(prior.param.p , nrow(value.it))))                   
        }                                                                                                                                  
        p.1var[,,s] <- value.it                                                                                                                                                                                                                                                        
      }                                                                                                                                    
      p.var[[q]] <- p.1var                                                                                                               
    }                                                                                                                                    
    list.list.cube.p[[it.idx]] <- p.var
    it.idx <- it.idx + 1
  }
  return(list.list.cube.p)
}



