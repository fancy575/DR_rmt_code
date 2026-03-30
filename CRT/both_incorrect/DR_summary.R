setwd("/home/xf97/CRT/05_16_24/correct_both")
library(abind)
summary_dt <- function(file_name,num=5,
                       true_value_cluster,
                       true_value_individual,trim=1000){


  all_out <- list()
  
  for(f in 1:num){

    load(paste(file_name,"(",f,")" ,".RData",sep=""))
    all_out <- c(all_out,Monte_out)
    
    
  }
  print(length(all_out))
  all_out <- all_out[1:trim]
  
  ori_out <- rep(list(array(numeric(),dim=c(dim(all_out[[1]][[1]])[1],dim(all_out [[1]][[1]] )[2],0 ))),4 )

  
  for(m in 1:length(all_out)){
    ori_out[[1]] <- abind(ori_out[[1]],as.matrix(all_out[[m]][[1]]))
    ori_out[[2]] <- abind(ori_out[[2]],as.matrix(all_out[[m]][[2]]))
    ori_out[[3]] <- abind(ori_out[[3]],as.matrix(all_out[[m]][[3]]))
    ori_out[[4]] <- abind(ori_out[[4]],as.matrix(all_out[[m]][[4]]))
    
    
  
    
  }
  
#  remove_id <- apply(ori_out[[3]], c(1,2), which.min)
#  remove_id <- unique(as.vector(remove_id[,1:3]))
  
#  for(e in 1:4){
#    ori_out[[e]] <- ori_out[[e]][,,-remove_id]
    
#  }
  
  
  
  ci_out <- rep(list(array(numeric(),dim=c(dim(ori_out[[1]])[1],6,dim(ori_out[[1]])[3] ))),4)
  
  
  for(e in 1:4){
    ci_out[[e]][,1,] <- ori_out[[e]][,1,] - qt(0.975,df=48) * sqrt(ori_out[[e]][,4,])
    ci_out[[e]][,2,] <- ori_out[[e]][,1,] + qt(0.975,df=48) * sqrt(ori_out[[e]][,4,])
    ci_out[[e]][,3,] <- ori_out[[e]][,2,] - qt(0.975,df=48) * sqrt(ori_out[[e]][,5,])
    ci_out[[e]][,4,] <- ori_out[[e]][,2,] + qt(0.975,df=48) * sqrt(ori_out[[e]][,5,])
    ci_out[[e]][,5,] <- ori_out[[e]][,3,] - qt(0.975,df=48) * sqrt(ori_out[[e]][,6,])
    ci_out[[e]][,6,] <- ori_out[[e]][,3,] + qt(0.975,df=48) * sqrt(ori_out[[e]][,6,])
    dimnames(ci_out[[e]])[1:2] <- list(dimnames(all_out[[1]][[1]])[[1]],
                                  c("S1_lower","S1_higher","S0_lower","S0_higher",
                                    "S1S0_lower","S1S0_higher") )
    
  }
  
  parm_sum <- rep(list(matrix(nrow = dim(ori_out[[1]])[1],ncol=9 )),4)
  
  
  for(e in 1:4){
    parm_sum[[e]][,c(1:3)] <- apply(ori_out[[e]][,1:3,],c(1,2),mean)
    parm_sum[[e]][,c(4:6)] <- apply(ori_out[[e]][,1:3,],c(1,2),sd)
    parm_sum[[e]][,c(7:9)] <- apply(sqrt(ori_out[[e]][,4:6,]),c(1,2),mean)
    
    colnames(parm_sum[[e]]) <-  c("S1_mean","S0_mean","S1S0_mean","S1_SD","S0_SD","S1S0_SD","S1_SE","S0_SE","S1S0_SE")
    rownames(parm_sum[[e]]) <- dimnames(all_out[[1]][[1]])[[1]]
    
  }
  
  
  names(parm_sum) <- c("RMST_cluster","RMST_individual","S_cluster","S_individual")
  
  
  CR_out <- rep(list(array(numeric(),dim=c(dim(ori_out[[1]])[1],3,dim(ori_out[[1]])[3] ))),4)
  true_value_list <- list(true_value_cluster[,c(3,5,7)],true_value_individual[,c(3,5,7)],
                          S_true_cluster <- true_value_cluster[,c(2,4,6)],  S_true_individual <- true_value_individual[,c(2,4,6)] )
  
  
  for(e in 1:4){
    CR_out[[e]][,1:3,] <- sweep(ci_out[[e]][,c(1,3,5),],c(1,2), as.matrix(true_value_list[[e]]),"<=" ) * sweep(ci_out[[e]][,c(2,4,6),],c(1,2), as.matrix(true_value_list[[e]]),">=" )*1 

    dimnames(CR_out[[e]])[1:2] <- list(dimnames(all_out[[1]][[1]])[[1]],
                                       c("S1","S0","S1S0") )
    
  }
  
  
  for(e in 1:4){
    CI_temp <- apply(CR_out[[e]], c(1,2), mean)
    parm_sum[[e]] <- abind(parm_sum[[e]],CI_temp)
    
    colnames(parm_sum[[e]])[10:12] <- c("S1_CR","S0_CR","S1S0_CR")
    
  }
  
  
  
  return(parm_sum)
  
  
  
}


true_value_cluster <- read.csv("/home/xf97/CRT/05_16_24/true/cluster_mean.csv")
true_value_individual <- read.csv("/home/xf97/CRT/05_16_24/true/individual_mean.csv")



sum_all <- summary_dt(file_name = "DR_correct_sim",num=5,
                      true_value_cluster,true_value_individual)

write.csv(sum_all[[1]],file="RMST_cluster.csv")
write.csv(sum_all[[2]],file="RMST_individual.csv")
write.csv(sum_all[[3]],file="S_cluster.csv")
write.csv(sum_all[[4]],file="S_individual.csv")

