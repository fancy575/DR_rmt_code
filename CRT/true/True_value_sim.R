source("True_calculate_MC.R")



Monte_out <- list()
target_time <- seq(0,6,by=0.001)

for(m in 1:100){
  surv_info <- cal_surv(
    M = 1000, # number of clusters
    M_parm = c(10, 90),           # cluster size from uniform(20,200) -> using 10..90 per your code
    frailty_trt = c(2, 2),        # frailty parameter for treatment 
    frailty_ctrl = c(4.5, 4.5),   # frailty parameter for control
    frailty_censor = c(9.5, 9.5), # frailty for censoring
    lambda0_trt = 0.01,            # baseline hazard for treatment
    lambda0_ctrl = 0.005,          # baseline hazard for control
    lambda0_trt_gap = 2,        # baseline hazard for trt for gap
    lambda0_ctrl_gap = 1,       # baseline hazard for control for gap
    lambda0_trt_end = 0.08,       # baseline hazard for trt for fatal
    lambda0_ctrl_end = 0.04,      # baseline hazard for control for fatal
    parm_cov_strate1 = c(1, 2, 1, -0.6, 1), # covariate effect for state1
    parm_state1_trt = -1,       # treatment effect for state1
    parm_cov_gap = c(-1, 1, -2, 1, 1),     # covariate effect for gap
    parm_gap_trt = -0.5,          # treatment effect for gap
    parm_cov_end = c(-1, 1, 2, -1, -1),  # covariate effect for fatal
    parm_end_trt = -2,            # treatment effect for fatal
    N_cov_parm = 1,             # effect for cluster size
    lambdac = 0.13,            # baseline hazard for censoring 
    censor_parm = c(1,0.5, -0.5, -0.8, 0.5),  # covariate effect for censoring
    seed=123, target_time=target_time # time to evaluate the estimand
    
  )
  

  Monte_out[[m]] <- surv_info
  print(m)
  
  save(Monte_out,file="true_sim.RData")
  
}







