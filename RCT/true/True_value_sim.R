source("True_calculate_MC.R")



Monte_out <- list()
target_time <- seq(0,6,by=0.001)

for(m in 1:100){
  surv_info <- cal_surv(
    M = 2, # number of clusters
    M_parm = c(1e4,1e4), # cluster size from uniform(20,200)
    lambda0_trt = 0.2, # baseline hazard for treatment
    lambda0_ctrl = 0.4, # baseline hazard for control
    lambda0_trt_gap = 0.5, ## baseline hazard for trt for gap
    lambda0_ctrl_gap = 1, ## baseline hazard for control for gap
    lambda0_trt_end = 0.1, ## baseline hazard for trt for fatal
    lambda0_ctrl_end = 0.15, ## baseline hazard for control for fatal
    parm_cov_strate1 = c(1,0.5,1), # covariate effect for state1
    parm_state1_trt = -1,# treatment effect for state1
    parm_cov_gap = c(1,0.5,0.5), # covariate effect for gap between state1 and state2
    parm_gap_trt = -1.5, # treatment effect for gap between state1 and state2
    parm_cov_end = c(0.5,1,1), ## covariate effect for fatal
    parm_end_trt = -1, ## covariate effect for fatal
    lambdac = 0.3, # baseline hazard for censoring 
    censor_parm = c(1.5,1,-2), # covariate effect for censoring
    seed=123, target_time=target_time # time to evaluate the estimand
    
  )
  

  Monte_out[[m]] <- surv_info
  print(m)
  
  save(Monte_out,file="true_sim.RData")
  
}







