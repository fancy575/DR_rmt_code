library(abind)
library(dplyr)

# Helper functions for closed form survival
# P(T_1>t) = exp(-(mu_1+mu_3)*t)
S_T1 <- function(t, mu1, mu3) {
  exp(-(mu1+mu3)*t)
}

# P(T_3>t) = exp(-mu_3*t)
S_T3 <- function(t, mu3) {
  exp(-mu3*t)
}

# P(T_2>t) = (mu_2/(mu_2 - mu_1))*exp(-(mu_1+mu_3)*t) - (mu_1/(mu_2 - mu_1))*exp(-(mu_2+mu_3)*t)
S_T2 <- function(t, mu1, mu2, mu3) {
  if(mu2 == mu_1) {
    # Avoid division by zero if very close; in practice, this should rarely happen
    # If mu2 ~ mu1, might need a limit approach, but let's assume mu2 != mu1 for now.
    return(NA)
  }
  (mu2/(mu2 - mu1))*exp(-(mu_1+mu_3)*t) - (mu_1/(mu2 - mu1))*exp(-(mu_2+mu_3)*t)
}


cal_surv <- function(
  M = 100, # number of clusters
  M_parm = c(20,200), # cluster size from uniform(20,200)
  frailty_trt = c(2,2), # frailty parameter for treatment 
  frailty_ctrl = c(4.5,4.5), # frailty parameter for control
  frailty_censor = c(9.5,9.5), # frailty for censoring (not used in closed form yet)
  lambda0_trt = 0.5, # baseline hazard for treatment state1
  lambda0_ctrl = 0.3, # baseline hazard for control state1
  lambda0_trt_gap = 1,   # baseline hazard for trt gap
  lambda0_ctrl_gap = 1.2,# baseline hazard for ctrl gap
  lambda0_trt_end = 0.003,# baseline hazard for trt fatal
  lambda0_ctrl_end = 0.008,# baseline hazard for ctrl fatal
  parm_cov_strate1 = c(0.2,-0.2,0.5,-0.5,0.5), # covariate effect for state1
  parm_state1_trt = -0.3,# treatment effect for state1
  parm_cov_gap = c(-0.5,0.5,-0.8,1,-0.8), # covariate effect for gap
  parm_gap_trt = -1, # treatment effect for gap
  parm_cov_end = c(-0.6,0.8,0.5,-0.3), ## covariate effect for fatal
  parm_end_trt = -0.6, ## treatment effect for fatal
  N_cov_parm = 0.4, # effect for cluster size
  lambdac = 0.3, # baseline hazard for censoring (not used here)
  censor_parm = c(0.5,0.3,-0.3,-0.2,0.8), # covariate effect for censoring (not used here)
  seed=123, 
  target_time # vector of times at which we evaluate survival probabilities
){
  set.seed(seed)
  


  surv_data <- array(dim=c(length(target_time),7,M))
  
  for(m in 1:M){
    ## Generate cluster size
    N_i <- round(runif(1,M_parm[1],M_parm[2]))
    
    ## Cluster level covariates
    W1 <- rbinom(1,1,0.5)
    W2 <- rnorm(1,N_i/50,1.5)
    
    ## Individual level covariates
    Z1 <- rnorm(N_i,log(N_i)/5,1)
    Z2 <- rbinom(N_i,1,0.5)

    ### TREATMENT GROUP
    trt <- 1
    B_trt <- rgamma(1,frailty_trt[1],frailty_trt[2])
    cov_mt_trt <- cbind(
      A=rep(trt,N_i),
      W1=rep(W1,N_i),
      W2=rep(W2,N_i),
      Z1=Z1,
      Z2=Z2,
      Z1Ni = Z1*N_i/50,
      Ni=rep(N_i/50,N_i) # cluster size cov
    )
    
    # State1 for treatment
    # Parm vector for state1 in trt: c(parm_state1_trt, parm_cov_strate1, N_cov_parm, N_int_parm)
    # cov_mt for trt has A, W1, W2, Z1, Z2, Ni
    # But we have only 4 covariates in parm_cov_strate1. 
    # The order of coefficients for state1 (trt=1) should match the input:
    # (parm_state1_trt, parm_cov_strate1, N_cov_parm, N_int_parm)
    # parm_cov_strate1 has length 4: for W1, W2, Z1, Z2 presumably.
    # So final vector: c(parm_state1_trt, parm_cov_strate1, N_cov_parm, N_int_parm)
    exp_cov_state1_trt <- exp(cov_mt_trt %*% c(parm_state1_trt, parm_cov_strate1, N_cov_parm))
    mu_state1_trt <- B_trt * (N_i/100) * lambda0_trt * exp_cov_state1_trt

    # Gap for treatment
    # Similar structure: c(parm_gap_trt, parm_cov_gap, N_cov_parm, N_int_parm)
    exp_cov_gap_trt <- exp(cov_mt_trt %*% c(parm_gap_trt, parm_cov_gap, N_cov_parm))
    mu_gap_trt <- B_trt * (N_i/100) * lambda0_trt_gap * exp_cov_gap_trt

    # Fatal for treatment
    # c(parm_end_trt, parm_cov_end, N_cov_parm, N_int_parm)
    exp_cov_end_trt <- exp(cov_mt_trt %*% c(parm_end_trt, parm_cov_end, N_cov_parm))
    mu_end_trt <- B_trt * (N_i/100) * lambda0_trt_end * exp_cov_end_trt

    # Compute the survival probabilities for each individual at each target_time and then average
    state1_trt_surv <- matrix(0, nrow=length(target_time), ncol=N_i)
    state2_trt_surv <- matrix(0, nrow=length(target_time), ncol=N_i)
    fatal_trt_surv  <- matrix(0, nrow=length(target_time), ncol=N_i)

    for (j in seq_along(target_time)) {
      t <- target_time[j]
      # For each individual i:
      # Note: mu_1 = mu_state1_trt[i], mu_2 = mu_gap_trt[i], mu_3 = mu_end_trt[i]
      state1_trt_surv[j,] <- S_T1(t, mu_state1_trt, mu_end_trt) # Vectorized if we pass vectors
      fatal_trt_surv[j,]  <- S_T3(t, mu_end_trt)
      # For T_2, we need elementwise computations since mu_1, mu_2, mu_3 differ by individual
      state2_trt_surv[j,] <- (mu_gap_trt/(mu_gap_trt - mu_state1_trt))*exp(-(mu_state1_trt+mu_end_trt)*t) -
                             (mu_state1_trt/(mu_gap_trt - mu_state1_trt))*exp(-(mu_gap_trt+mu_end_trt)*t)
    }

    # Take means over individuals
    # state1_trt, state2_trt, fatal_trt are NxT, take mean over N
    cluster_state1_trt <- rowMeans(state1_trt_surv)
    cluster_state2_trt <- rowMeans(state2_trt_surv)
    cluster_fatal_trt  <- rowMeans(fatal_trt_surv)

    ### CONTROL GROUP
    trt <- 0
    B_ctrl <- rgamma(1,frailty_ctrl[1],frailty_ctrl[2])
    cov_mt_ctrl <- cbind(
      A=rep(trt,N_i),
      W1=rep(W1,N_i),
      W2=rep(W2,N_i),
      Z1=Z1,
      Z2=Z2,
      Z1Ni = Z1*N_i/50,
      Ni=rep(N_i/50,N_i)

    )
    # For control, note that we no longer have the interaction terms in the same way:
    # The code provided for ctrl is:
    # c(parm_state1_trt, parm_cov_strate1, N_cov_parm) -- Actually, notice in original code, the control arm didn't apply N_int_parm for state1 and others. 
    # We must be consistent with original code. Original code for control state1:
    # exp_cov_state1_ctrl <- exp(c(cov_mt %*% c(parm_state1_trt,parm_cov_strate1,N_cov_parm)))
    # That means control's state1 hazard does NOT include the interaction term N_int_parm.
    # Similarly for gap and end:
    # control uses c(parm_gap_trt,parm_cov_gap,N_cov_parm) and c(parm_end_trt,parm_cov_end,N_cov_parm) without N_int_parm.

    exp_cov_state1_ctrl <- exp(cov_mt_ctrl %*% c(parm_state1_trt, parm_cov_strate1, N_cov_parm))
    mu_state1_ctrl <- B_ctrl*(N_i/100)*lambda0_ctrl*exp_cov_state1_ctrl

    exp_cov_gap_ctrl <- exp(cov_mt_ctrl %*% c(parm_gap_trt, parm_cov_gap, N_cov_parm))
    mu_gap_ctrl <- B_ctrl*(N_i/100)*lambda0_ctrl_gap*exp_cov_gap_ctrl

    exp_cov_end_ctrl <- exp(cov_mt_ctrl %*% c(parm_end_trt, parm_cov_end, N_cov_parm))
    mu_end_ctrl <- B_ctrl*(N_i/100)*lambda0_ctrl_end*exp_cov_end_ctrl

    # Compute survival for control
    state1_ctrl_surv <- matrix(0, nrow=length(target_time), ncol=N_i)
    state2_ctrl_surv <- matrix(0, nrow=length(target_time), ncol=N_i)
    fatal_ctrl_surv  <- matrix(0, nrow=length(target_time), ncol=N_i)

    for (j in seq_along(target_time)) {
      t <- target_time[j]
      # Vectorized:
      state1_ctrl_surv[j,] <- exp(-(mu_state1_ctrl+mu_end_ctrl)*t) # T_1>t
      fatal_ctrl_surv[j,]  <- exp(-mu_end_ctrl*t)                  # T_3>t

      state2_ctrl_surv[j,] <- (mu_gap_ctrl/(mu_gap_ctrl - mu_state1_ctrl))*exp(-(mu_state1_ctrl+mu_end_ctrl)*t) -
                              (mu_state1_ctrl/(mu_gap_ctrl - mu_state1_ctrl))*exp(-(mu_gap_ctrl+mu_end_ctrl)*t)
    }

    # Cluster means for control
    cluster_state1_ctrl <- rowMeans(state1_ctrl_surv)
    cluster_state2_ctrl <- rowMeans(state2_ctrl_surv)
    cluster_fatal_ctrl  <- rowMeans(fatal_ctrl_surv)

    # Store cluster results
    surv_data[,1,m] <- cluster_state1_trt
    surv_data[,2,m] <- cluster_state2_trt
    surv_data[,3,m] <- cluster_fatal_trt
    surv_data[,4,m] <- cluster_state1_ctrl
    surv_data[,5,m] <- cluster_state2_ctrl
    surv_data[,6,m] <- cluster_fatal_ctrl
    surv_data[,7,m] <- N_i

    print(m)
  }

  dimnames(surv_data)[2] <- list(c("state1_trt","state2_trt","fatal_trt","state1_ctrl","state2_ctrl","fatal_ctrl","N_i"))
  dimnames(surv_data)[1] <- list(target_time)

  # Compute cluster-level means (averaging over M clusters)
  cluster_sum_prep <- surv_data[,c(1:7),]
  cluster_mean <- apply(cluster_sum_prep, c(1,2), mean)

  # Compute individual-level means (weighting by cluster size)
  individual_sum_prep <- sweep(cluster_sum_prep, 3, surv_data[1,7,], "*")
  individual_sum <- apply(individual_sum_prep, c(1,2), sum)
  individual_mean <- individual_sum / sum(surv_data[1,7,])

  out <- abind(cluster_mean, individual_mean, along=3)
  dimnames(out)[3] <- list(c("cluster","individual"))
  
  return(out)
}



