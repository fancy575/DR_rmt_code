calculate_integral <- function(S1, S2, time, target_time) {
  # Ensure inputs are valid
  if (length(S1) != length(S2) || length(S1) != length(time)) {
    stop("S1, S2, and time must have the same length.")
  }
  
  # Subset time and survival probabilities up to the target time
  valid_indices <- which(time <= target_time)
  truncated_time <- time[valid_indices]
  truncated_S1 <- S1[valid_indices]
  truncated_S2 <- S2[valid_indices]
  
  # Use the trapezoid rule to compute the integral
  integral <- sum((truncated_S1[-1] * truncated_S2[-1] + truncated_S1[-length(truncated_S1)] * truncated_S2[-length(truncated_S2)]) / 2 * diff(truncated_time))
  
  return(integral)
}




load("~/Research/CRT_multi/RCT/v2/true/true_sim.RData")
time <- seq(0,6,by=0.001)
target <- c(0.5,1,1.5,2,2.5,3,3.5)

# Assuming `Monte_out` is a list where each element is a 3D array (t * 7 * 2)
# Initialize the dimensions of the resulting array
t <- dim(Monte_out[[1]])[1]
states <- dim(Monte_out[[1]])[2] # 7 states
levels <- dim(Monte_out[[1]])[3] # 2 levels (cluster-level and individual-level)

# Create an array to store the mean values
mean_array <- array(0, dim = c(t, states, levels))

# Loop through each cell to calculate the mean across all elements in the list
for (time in 1:t) {
  for (state in 1:states) {
    for (level in 1:levels) {
      # Extract the values across all list elements for the current cell
      values <- sapply(Monte_out, function(x) x[time, state, level])
      # Compute the mean for the current cell
      mean_array[time, state, level] <- mean(values)
    }
  }
}

# Print or use the resulting array
mean_array
dimnames(mean_array) <- dimnames(Monte_out[[1]])

cluster_S <- mean_array[as.numeric(dimnames(mean_array)[[1]]) %in% target ,-7,1]
individual_S <- mean_array[as.numeric(dimnames(mean_array)[[1]]) %in% target ,-7,2]

## calculate net win

cluster_win <- matrix(nrow=length(target),ncol=6)
individual_win <- matrix(nrow=length(target),ncol=6)
colnames(cluster_win) <- colnames(individual_win) <- c("s11s02","s12s03","s13",
                                                       "s01s12","s02s13","s03")


for(t in 1:length(target)){
  cluster_win[t,1] <- calculate_integral(mean_array[,1,1],mean_array[,5,1],time=as.numeric(dimnames(Monte_out[[1]])[[1]] ) , target_time = target[t] )
  cluster_win[t,2] <- calculate_integral(mean_array[,2,1],mean_array[,6,1],time=as.numeric(dimnames(Monte_out[[1]])[[1]] ) , target_time = target[t] )
  cluster_win[t,3] <- calculate_integral(mean_array[,3,1],rep(1,dim(mean_array)[1]),time=as.numeric(dimnames(Monte_out[[1]])[[1]] ) , target_time = target[t] )
  
  cluster_win[t,4] <- calculate_integral(mean_array[,4,1],mean_array[,2,1],time=as.numeric(dimnames(Monte_out[[1]])[[1]] ) , target_time = target[t] )
  cluster_win[t,5] <- calculate_integral(mean_array[,5,1],mean_array[,3,1],time=as.numeric(dimnames(Monte_out[[1]])[[1]] ) , target_time = target[t] )
  cluster_win[t,6] <- calculate_integral(mean_array[,6,1],rep(1,dim(mean_array)[1]),time=as.numeric(dimnames(Monte_out[[1]])[[1]] ) , target_time = target[t] )
  
  
  individual_win[t,1] <- calculate_integral(mean_array[,1,2],mean_array[,5,2],time=as.numeric(dimnames(Monte_out[[1]])[[1]] ) , target_time = target[t] )
  individual_win[t,2] <- calculate_integral(mean_array[,2,2],mean_array[,6,2],time=as.numeric(dimnames(Monte_out[[1]])[[1]] ) , target_time = target[t] )
  individual_win[t,3] <- calculate_integral(mean_array[,3,2],rep(1,dim(mean_array)[1]),time=as.numeric(dimnames(Monte_out[[1]])[[1]] ) , target_time = target[t] )
  
  individual_win[t,4] <- calculate_integral(mean_array[,4,2],mean_array[,2,2],time=as.numeric(dimnames(Monte_out[[1]])[[1]] ) , target_time = target[t] )
  individual_win[t,5] <- calculate_integral(mean_array[,5,2],mean_array[,3,2],time=as.numeric(dimnames(Monte_out[[1]])[[1]] ) , target_time = target[t] )
  individual_win[t,6] <- calculate_integral(mean_array[,6,2],rep(1,dim(mean_array)[1]),time=as.numeric(dimnames(Monte_out[[1]])[[1]] ) , target_time = target[t] )
  
  
}

cluster_win <- cbind(cluster_win[,1:3],rowSums(cluster_win[,1:3]),
                     cluster_win[,4:6],rowSums(cluster_win[,4:6]),
                     cluster_win[,1]-cluster_win[,4],cluster_win[,2] - cluster_win[,5],
                     cluster_win[,3] -cluster_win[,6] )


cluster_win <- cbind(cluster_win ,cluster_win[,4] - cluster_win[,8])


individual_win <- cbind(individual_win[,1:3],rowSums(individual_win[,1:3]),
                        individual_win[,4:6],rowSums(individual_win[,4:6]),
                        individual_win[,1]-individual_win[,4],individual_win[,2] - individual_win[,5],
                        individual_win[,3] -individual_win[,6] )


individual_win <- cbind(individual_win ,individual_win[,4] - individual_win[,8])

colnames(cluster_win)[c(4,8:12)] <- colnames(individual_win)[c(4,8:12)] <- 
  c("s1_sum","s0_sum", "diff_stage1","diff_stage2","diff_stage3","sum_diff" )


write.csv(cluster_S,file="cluster_S.csv")
write.csv(individual_S,file="individual_S.csv")

write.csv(cluster_win,file="cluster_win.csv")
write.csv(individual_win,file="individual_win.csv")
