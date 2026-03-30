source("DR_variance.R")
library(frailtyEM)

DR_cal <- function(surv_dt, etime="Time",censor = "C_ind",
                   trt = "A",
                   censor_cov=c("W1","W2","Z1","Z2"), ## covariates for censoring probability
                   surv_cov=c("W1","W2","Z1","Z2"), ## covariates for probability in augmentation
                   strata="M", ## target treatment group for the estimates
                   RMST_target_time = c(0.1,0.2,0.5,1,2),
                   S_target_time=c()){
  
  ## calculate true propensity score
  A_extract <- c()
  cluster_grp <- unique(surv_dt[,strata])
  
  
  for(g in 1:length(cluster_grp)){
    temp_dt <- surv_dt[which(surv_dt[,strata] == cluster_grp[g]),]
    A_extract <- c(A_extract,temp_dt[1,trt])  
  
  }
  
  trt_prob_table <- prop.table(table(A_extract))
  
  ## Calculate the estimate and variance for trt=1
  
  surv_dt <- surv_dt[order(surv_dt[,etime]),]

  
  ## Calculate the PH model for the survival probability
  subset_dt <- surv_dt[which(surv_dt[,trt] == 1),]

  


  frail_formula_e <- as.formula( paste(paste("Surv(",etime,",",censor,") ~",
                                           paste(surv_cov,collapse = "+"), "+cluster(",strata,")",
                                           sep="" )))
  frail_e <- emfrail(frail_formula_e,data=subset_dt,distribution = emfrail_dist(dist = "gamma", theta = 2))
  
  #frail_e$coefficients
  #exp(frail_e$logtheta)
  
  frail_formula_c <- as.formula( paste(paste("Surv(",etime,",",censor,"==0) ~",
                                           paste(censor_cov,collapse = "+"), "+cluster(",strata,")",
                                           sep="" )))
  frail_c <- emfrail(frail_formula_c,data=subset_dt,distribution = emfrail_dist(dist = "gamma", theta = 2))
  
  surv_dt0 <- surv_dt
  surv_dt0[,trt] <- 1-surv_dt0[,trt]
  
  ## Calculate the PH model for the survival probability
  subset_dt0 <- surv_dt0[which(surv_dt0[,trt] == 1),]
  
  frail_e0 <- emfrail(frail_formula_e,data=subset_dt0,distribution = emfrail_dist(dist = "gamma", theta = 2))
  frail_c0 <- emfrail(frail_formula_c,data=subset_dt0,distribution = emfrail_dist(dist = "gamma", theta = 2))
  
  
  
  DR_est <- DR_estimate(ftime=surv_dt[,etime],delta = surv_dt[,censor],trt=surv_dt[,trt],
                        strata = surv_dt[,strata],
                        trt_prob1 = trt_prob_table[2],trt_prob0 = trt_prob_table[1],
                        censor_cov = as.matrix(surv_dt[,censor_cov]),
                        surv_cov = as.matrix(surv_dt[,surv_cov]),
                        censor_fit1 =frail_c$coefficients,censor_fit0 = frail_c0$coefficients,
                        beta_c1 = exp(frail_c$logtheta) , beta_c0 = exp(frail_c0$logtheta) ,
                        surv_fit1 = frail_e$coefficients, surv_fit0 =frail_e0$coefficients,
                        beta_s1 = exp(frail_e$logtheta) ,  beta_s0 = exp(frail_e0$logtheta),
                        e_time = unique(surv_dt[,etime]))
  
  
  
  DR_var_comp <- DR_var_comp(surv_dt = surv_dt,etime=etime,censor=censor,trt=trt,
                                  trt_prob1 = trt_prob_table[2],trt_prob0 = trt_prob_table[1],
                                  censor_cov=censor_cov, 
                                  surv_cov=surv_cov,
                                  strata=strata,
                                  landmark_time = RMST_target_time)
  
  ## recalculate RMST based on target time
  time_ind <- findInterval(RMST_target_time,DR_est$event_time)
  time_diff = RMST_target_time - DR_est$event_time[time_ind]
  S_cluster_prep1 = DR_est$S_cluster[time_ind,]
  S_ind_prep1 = DR_est$S_individual[time_ind,]
  
  RMST_cluster_add = sweep(S_cluster_prep1,1, time_diff,"*")
  RMST_ind_add = sweep(S_ind_prep1,1, time_diff,"*")
  
  RMST_out_cluster = cbind(DR_est$RMST_cluster_out[time_ind,] + RMST_cluster_add,DR_var_comp$Cluster_RMST)
  RMST_out_ind = cbind(DR_est$RMST_ind_out[time_ind,] + RMST_ind_add,DR_var_comp$Individual_RMST )
  
  
  
  if(is.null(S_target_time)){
    S_out_cluster <- cbind(DR_est$S_cluster,DR_var_comp$Cluster_S)
    S_out_ind <- cbind(DR_est$S_individual,DR_var_comp$Individual_S)
    
  }else{
    time_ind <- findInterval(S_target_time,DR_est$event_time)
    S_cluster_part <- DR_est$S_cluster[time_ind,]
    S_ind_part <- DR_est$S_individual[time_ind,]
    S_cluster_var_part <- DR_var_comp$Cluster_S[time_ind,]
    S_ind_var_part <- DR_var_comp$Individual_S[time_ind,]
    
    S_out_cluster <- cbind(S_cluster_part,S_cluster_var_part)
    S_out_ind <- cbind(S_ind_part,S_ind_var_part)
    
    
  }
  
  colnames(RMST_out_cluster) <- colnames(RMST_out_ind) <- colnames(S_out_cluster) <- colnames(S_out_ind) <- 
    c("S1","S0","S1-S0","var_S1","var_S0","var_S1-S0","var_cov")
  
  rownames(RMST_out_cluster) <- rownames(RMST_out_ind) <- RMST_target_time
  if(is.null(S_target_time)){
    rownames(S_out_cluster) <- rownames(S_out_ind) <- unique(surv_dt[,etime])
  }else{
    rownames(S_out_cluster) <- rownames(S_out_ind) <- S_target_time
  }
  
  return(list(RMST_cluster=RMST_out_cluster,RMST_individual=RMST_out_ind,S_cluster=S_out_cluster,S_individual=S_out_ind))
  
  
}