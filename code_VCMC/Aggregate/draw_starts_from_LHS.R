library(lhs)


transform_u_to_m <- function(u_l, S_minus_1, C_plus_1){
  Mprime <- matrix(0, nrow = S_minus_1, ncol = C_plus_1)
  for(j in (1:C_plus_1)){
    Mprime[1,j] <- (1 - (1 - u_l[1 + S_minus_1*(j - 1)])^(1/S_minus_1))
    for(i in (2:S_minus_1)){
      Mprime[i,j] <- (1 - sum(Mprime[(1:i-1),j]))*(1 - (1 - u_l[1 + S_minus_1*(j - 1)])^(1/(S_minus_1 + 1 - i)))
    }
  }
  M <- rbind(Mprime, (1 - apply(Mprime, 2, sum)))
}


draw_LHS_starting_points <- function(n.starting.points, S, n.clust){
  base_sample <- randomLHS(n.starting.points, (S - 1)*(n.clust + 1))
  
  u_l <- base_sample[1,]
  
  
  list_starting_points <- apply(base_sample, 1, transform_u_to_m, S_minus_1 = S - 1, C_plus_1 = n.clust + 1, simplify = F)
}

if (sys.nframe() == 0){#equivalent to if __name__=="__main__":
  S <- 4
  n.clust <- 5
  n.starting.points <- 300
  set.seed(123)
  starting_points <- draw_LHS_starting_points(n.starting.points, S, n.clust)
}
