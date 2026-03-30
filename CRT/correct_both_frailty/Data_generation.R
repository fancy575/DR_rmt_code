#setwd("C:/Users/fancy/OneDrive - Yale University/CRT/04_18_24")
library(tidyr)
library(dplyr)
gen_surv <- function(
    M = 100, # number of clusters
    M_parm = c(20,200), # cluster size from uniform(20,200)
    frailty_trt = c(2,2), # frailty parameter for treatment 
    frailty_ctrl = c(4.5,4.5), # frailty parameter for control
    frailty_censor = c(9.5,9.5), # frailty for censoring
    lambda0_trt = 0.5, # baseline hazard for treatment
    lambda0_ctrl = 0.3, # baseline hazard for control
    lambda0_trt_gap = 1, ## baseline hazard for trt for gap
    lambda0_ctrl_gap = 1.2, ## baseline hazard for control for gap
    lambda0_trt_end = 0.003, ## baseline hazard for trt for fatal
    lambda0_ctrl_end = 0.008, ## baseline hazard for control for fatal
    parm_cov_strate1 = c(0.2,-0.2,0.5,-0.5), # covariate effect for state1
    parm_state1_trt = -0.3,# treatment effect for state1
    parm_cov_gap = c(-0.5,0.5,-0.8,1), # covariate effect for gap between state1 and state2
    parm_gap_trt = -1, # treatment effect for gap between state1 and state2
    parm_cov_end = c(-0.6,0.8,0.5,-0.3), ## covariate effect for fatal
    parm_end_trt = -0.6, ## covariate effect for fatal
    N_cov_parm = 0.4, # effect for cluster size
    lambdac = 0.3, # baseline hazard for censoring 
    censor_parm = c(0.5,0.3,-0.3,-0.2), # covariate effect for censoring
    cut = 7,
    seed=123
  
){
  
  set.seed(seed)
  
  gen_data <- data.frame()
  
  assign_trt <- sample(1:M,M/2,replace=F)
  
  for(m in 1:M){
    
    N_i <- round(runif(1,M_parm[1],M_parm[2]))

    
    ## Generate cluster level covariate
    W1 <- rbinom(1,1,0.5)
    W2 <- rnorm(1,N_i/50,1.5)
    
    ## Generate treatment assignment from logistic regression
    #p <- 1/(1+exp(- c(trt_parm %*% as.matrix(c(1,W1,W2),ncol=1)) ))
    #A <- rbinom(1,1,p)
    A <- ifelse(m %in% assign_trt, 1,0 )
    
    
    ## Generate individual level covariate
    Z1 <- rnorm(N_i,log(N_i)/5,1)
    Z2 <- rbinom(N_i,1,0.5)
    
    ## Generate Frailty
    if(A == 1){
      B <- rgamma(1,frailty_trt[1],frailty_trt[2])
    }else if(A == 0){
      B <- rgamma(1,frailty_ctrl[1],frailty_ctrl[2])
    }
    
    ## Form the covariate matrix
    cov_mt <- cbind(rep(A,N_i),rep(W1,N_i),rep(W2,N_i),Z1,Z2,N_i/50*Z1,N_i/50)
    colnames(cov_mt) <- c("A","W1","W2","Z1","Z2","Z1Ni","N_i")
    
    ## state 1
    exp_cov_state1 <- exp(c(cov_mt %*% c(parm_state1_trt,parm_cov_strate1,N_cov_parm)))
    
    mu_state1 <- B*N_i/100*ifelse(A==1,lambda0_trt,lambda0_ctrl)*exp_cov_state1
    
    t1 <- -log(1-runif(N_i))/(mu_state1)
    
    ## state 2
    
    exp_cov_gap <- exp(c(cov_mt %*% c(parm_gap_trt,parm_cov_gap,N_cov_parm)))
    
    mu_gap <- B*N_i/100*ifelse(A==1,lambda0_trt_gap,lambda0_ctrl_gap) *exp_cov_gap

    gap <- -log(1-runif(N_i))/(mu_gap)
    
    t2 <- t1 + gap
    
    ## fatal
    
    exp_cov_end <- exp(c(cov_mt %*% c(parm_end_trt,parm_cov_end,N_cov_parm)))
    
    mu_end <- B*N_i/100* ifelse(A==1,lambda0_trt_end,lambda0_ctrl_end ) *exp_cov_end
    
    
    D <- -log(1-runif(N_i))/(mu_end)
    
    
    ## Form covariate matrix for censoring
    B_c <- rgamma(1,frailty_censor[1],frailty_censor[2])
    
    
    cov_censor <- cbind(rep(A,N_i),rep(W1,N_i),rep(W2,N_i),Z1,Z2)
    colnames(cov_censor) <- c("A","W1","W2","Z1","Z2")
    exp_cov_censor <- exp(c(cov_censor %*% censor_parm))
    mu_censor <- lambdac * B_c * exp_cov_censor
    
    C <- -log(1-runif(N_i))/(mu_censor)
    C <- pmin(C,cut)
    
    
    temp_data <- data.frame(M=m,W1=W1,W2=W2,A=A,Z1=Z1,Z2=Z2,Z1Ni=Z1*N_i/50,
                            T1 = ifelse(t1 == pmin(t1, t2, D, C), t1, NA),
                            T2 = ifelse(t1 < t2 & t2 < pmin(D, C), t2, NA),
                            T3 = ifelse(D < C, D, C),
                            Delta = as.integer(D <= C),t1=t1,t2=t2,D=D,C=C)
    gen_data <- rbind(gen_data,temp_data)
    
    
  }
  
  gen_data$id <- 1:nrow(gen_data)
  long_data <- gen_data %>%
    pivot_longer(
      cols = c(T1, T2, T3),           # Specify columns to transform
      names_to = "obs_T_name",        # New column for variable names
      values_to = "obs_T"             # New column for values
    )%>%
    filter(!is.na(obs_T)) %>%         # Remove rows with NA in obs_T
    mutate(
      Delta = case_when(
        obs_T_name == "T1" ~ 1,       # Recode Delta to 1 if obs_T_name is T1
        obs_T_name == "T2" ~ 2,       # Recode Delta to 2 if obs_T_name is T2
        obs_T_name == "T3" & Delta == 1 ~ 3,  # Recode Delta to 3 if obs_T_name is T3 and Delta is 1
        TRUE ~ Delta                  # Keep Delta as is for other cases
      )
    ) %>%
    select(-c(t1, t2, D, C, obs_T_name)) %>%  # Remove specified columns
    select(id, obs_T, Delta, M, A, W1, W2, Z1, Z2,Z1Ni)  # Reorder columns
  
  return(as.data.frame(long_data))
  
  
  
}
