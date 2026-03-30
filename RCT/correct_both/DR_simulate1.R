source("Data_generation.R")
source("DR_sw_win_cal.R")

MC <- 1500
tau <- c(0.5,1,1.5,2,2.5,3,3.5)

Monte_out <- list()

for (m in 1:MC){
  
  gen_data <- gen_surv(
    M = 2, # number of clusters
    M_parm = c(1000,1000), # cluster size from uniform(20,200)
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
    lambdac = 0.26, # baseline hazard for censoring 
    censor_parm = c(2,-1.5,-1,-2), # covariate effect for censoring
    cut = Inf,
    seed=123*m # Predefined seed for reproducibility
    
  )
  
  ## Calculate N


  
    temp_cal <- tryCatch(
      DR_sw_win_cal(
        gen_data,
        etime  = "obs_T",
        status = "Delta",
        id     = "id",
        trt    = "A",
        censor_cov = c("Z1","Z2","Z1Z2"),   # covariates for censoring probability
        surv_cov   = c("Z1","Z2","Z1Z2"),   # covariates for augmentation
        strata = "M",
        tau    = tau
      ),
      error = function(e) {
        cat(sprintf("m=%d DR_sw_win_cal error: %s\n", m, conditionMessage(e)))
        NULL
      }
    )
  
  Monte_out[[m]] <- temp_cal
  print(m)
  
  save(Monte_out,file="DR_both_correct_sim1.RData")
}
