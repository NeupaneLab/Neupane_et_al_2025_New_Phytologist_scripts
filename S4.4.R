library(treeplyr)
library(castor)
library(phylopath)
library(ratematrix)
#library(SCATE.shortcourse)
library(MCMCglmmRAM)
library(foreach)
library(doParallel)
library(ggplot2)
library(tidyr)
setwd("~/repo/Sec_wood_analyses/Mar2020")

threshold_data <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/S4.4/new_mydata_twoPPtypes.RDS")
rownames(threshold_data) <- NULL

threshold_data$phenology <- ifelse(threshold_data$phenology == 1, "EV", "D") 
threshold_data$habit <- ifelse(threshold_data$habit == 1, "W", "H") 
threshold_data$phenology <- as.factor(threshold_data$phenology)
threshold_data$habit <- as.factor(threshold_data$habit)

#tree <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/S4.4/phylogeny")


threshold_data <- data.frame(threshold_data)

plot(threshold_data$log_PP_025, threshold_data$log_PP_99)

ntaxa <- length(tree$tip.label)

registerDoParallel(cores=40)

RES <- foreach(i=1:5) %dopar% { ## %dopar% {
  taxa_remove <- sample(threshold_data$animal, 307)
  dataT<- threshold_data
  dataT[dataT$animal %in% taxa_remove, ]$habit = NA
  
  saveRDS(taxa_remove, paste( "/home/suman/repo/Sec_wood_analyses/Mar2020/random307/taxa_remove",i, ".rds", sep=""))
  
  ##########
  prior6=list(R=list(V=diag(6)*1e-15, fix=1), G=list(G1=list(V=diag(6), nu=0.002)))  # With reduced models the residual covariance matrix should be fixed at zero.
  VD_SL_phe_logLowTmp_habit<-MCMCglmm(cbind(log_SL, log_VD, logLowTmp, phe_tmp, phenology, habit)~trait-1, nitt =100000,thin = 100, burnin=10000, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree, reduced=TRUE, data=dataT, prior=prior6, pr=TRUE, pl=TRUE, family=c("gaussian","gaussian", "gaussian","gaussian", "threshold", "threshold"))
  RES_VDSLTmpPhehabit <- VD_SL_phe_logLowTmp_habit$Liab[,(5*ntaxa+1):(6*ntaxa)]
  colnames(RES_VDSLTmpPhehabit) <- tree$tip.label
  
  pred_sl_vd_tmp_phe_habit <- apply(RES_VDSLTmpPhehabit, 2, function(x) sum(x>0)/length(x))
  saveRDS(pred_sl_vd_tmp_phe_habit,paste("/home/suman/repo/Sec_wood_analyses/Mar2020/crandom307/pred_sl_vd_tmp_phe_habit", i, ".rds", sep=""))
  
  data_pre <- select(threshold_data, animal, habit)
  data_pre$pred_sl_vd_tmp_phe_habit <- pred_sl_vd_tmp_phe_habit
  data_pre$habit <- ifelse(data_pre$habit=="W", 1,0)
  reduced <- data_pre[data_pre$animal %in% taxa_remove,]
  probs_reduced_sl_vd_tmp_phe_habit <- c((1-reduced$pred_sl_vd_tmp_phe_habit[reduced$habit==0]),(reduced$pred_sl_vd_tmp_phe_habit[reduced$habit==1]))

  rm(VD_SL_phe_logLowTmp_habit)
  rm(RES_VDSLTmpPhehabit)
  
  ##########
  colnames(dataT)[5] <- "log_PP"
  prior5=list(R=list(V=diag(5)*1e-15, fix=1), G=list(G1=list(V=diag(5), nu=0.002)))  # With reduced models the residual covariance matrix should be fixed at zero.
  VD_SL_logLowTmp_PP025_habit<-MCMCglmm(cbind(log_SL, log_VD, logLowTmp, log_PP, habit)~trait-1, nitt =100000,thin = 100, burnin=10000, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree, reduced=TRUE, data=dataT, prior=prior5, pr=TRUE, pl=TRUE, family=c("gaussian","gaussian", "gaussian","gaussian",  "threshold"))
  RES_VD_SL_logLowTmp_PP025_habit <- VD_SL_logLowTmp_PP025_habit$Liab[,(4*ntaxa+1):(5*ntaxa)]
  colnames(RES_VD_SL_logLowTmp_PP025_habit) <- tree$tip.label
  
  pred_VD_SL_logLowTmp_PP025_habit <- apply(RES_VD_SL_logLowTmp_PP025_habit, 2, function(x) sum(x>0)/length(x))
  saveRDS(pred_VD_SL_logLowTmp_PP025_habit,paste("/home/suman/repo/Sec_wood_analyses/Mar2020/random307/pred_VD_SL_logLowTmp_PP025_habit", i, ".rds", sep=""))
 
  #data_pre <- select(threshold_data, animal, habit)
  data_pre$pred_VD_SL_logLowTmp_PP025_habit <- pred_VD_SL_logLowTmp_PP025_habit
  
  #data_pre$habit <- ifelse(data_pre$habit=="W", 1,0)
  reduced <- data_pre[data_pre$animal %in% taxa_remove,]
  probs_reduced_VD_SL_logLowTmp_PP025_habit <- c((1-reduced$pred_VD_SL_logLowTmp_PP025_habit[reduced$habit==0]),(reduced$pred_VD_SL_logLowTmp_PP025_habit[reduced$habit==1]))
  
  
  rm(VD_SL_logLowTmp_PP025_habit)
  rm(RES_VD_SL_logLowTmp_PP025_habit)
  
  ##########
  colnames(dataT)[5] <- "log_PP_025"
  colnames(dataT)[6] <- "log_PP"
  
  prior5=list(R=list(V=diag(5)*1e-15, fix=1), G=list(G1=list(V=diag(5), nu=0.002)))  # With reduced models the residual covariance matrix should be fixed at zero.
  VD_SL_logLowTmp_PP099_habit<-MCMCglmm(cbind(log_SL, log_VD, logLowTmp, log_PP, habit)~trait-1, nitt =100000,thin = 100, burnin=10000, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree, reduced=TRUE, data=dataT, prior=prior5, pr=TRUE, pl=TRUE, family=c("gaussian","gaussian", "gaussian","gaussian",  "threshold"))
  RES_VD_SL_logLowTmp_PP099_habit <- VD_SL_logLowTmp_PP099_habit$Liab[,(4*ntaxa+1):(5*ntaxa)]
  colnames(RES_VD_SL_logLowTmp_PP099_habit) <- tree$tip.label
  
  pred_VD_SL_logLowTmp_PP099_habit <- apply(RES_VD_SL_logLowTmp_PP099_habit, 2, function(x) sum(x>0)/length(x))
  
  saveRDS(pred_VD_SL_logLowTmp_PP099_habit,paste("/home/suman/repo/Sec_wood_analyses/Mar2020/random307/pred_VD_SL_logLowTmp_PP099_habit", i, ".rds", sep=""))
  
  #data_pre <- select(threshold_data, animal, habit)
  data_pre$pred_VD_SL_logLowTmp_PP099_habit <- pred_VD_SL_logLowTmp_PP099_habit
  
  #data_pre$habit <- ifelse(data_pre$habit=="W", 1,0)
  reduced <- data_pre[data_pre$animal %in% taxa_remove,]
  probs_reduced_VD_SL_logLowTmp_PP099_habit <- c((1-reduced$pred_VD_SL_logLowTmp_PP099_habit[reduced$habit==0]),(reduced$pred_VD_SL_logLowTmp_PP099_habit[reduced$habit==1]))
 
  rm(VD_SL_logLowTmp_PP099_habit)
  rm(RES_VD_SL_logLowTmp_PP099_habit)
  
  
  ##########
  prior4=list(R=list(V=diag(4)*1e-15, fix=1), G=list(G1=list(V=diag(4), nu=0.002, fix=4)))  # With reduced models the residual covariance matrix should be fixed at zero.
  VD_SL_logLowTmp_habit<-MCMCglmm(cbind(log_VD,log_SL,logLowTmp , habit)~trait-1, nitt =100000,thin = 100, burnin=10000, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree, reduced=TRUE, data=dataT, prior=prior4, pr=TRUE, pl=TRUE, family=c("gaussian", "gaussian",  "gaussian", "threshold"))
  
  RES_VDSLTmphabit <- VD_SL_logLowTmp_habit$Liab[,(3*ntaxa+1):(4*ntaxa)]
  
  colnames(RES_VDSLTmphabit) <- tree$tip.label
  pred_vd_sl_Tmp_habit <- apply(RES_VDSLTmphabit, 2, function(x) sum(x>0)/length(x))
  
  saveRDS(pred_vd_sl_Tmp_habit,paste("/home/suman/repo/Sec_wood_analyses/Mar2020/random307/pred_vd_sl_Tmp_habit", i, ".rds", sep=""))
  
  #data_pre <- select(threshold_data, animal, habit)
  data_pre$pred_vd_sl_Tmp_habit <- pred_vd_sl_Tmp_habit
  
  #data_pre$habit <- ifelse(data_pre$habit=="W", 1,0)
  reduced <- data_pre[data_pre$animal %in% taxa_remove,]
  probs_reduced_vd_sl_Tmp_habit <- c((1-reduced$pred_vd_sl_Tmp_habit[reduced$habit==0]),(reduced$pred_vd_sl_Tmp_habit[reduced$habit==1]))
  
  rm(VD_SL_logLowTmp_habit)
  rm(RES_VDSLTmphabit)
  

  ##########
  prior3=list(R=list(V=diag(3)*1e-15, fix=1), G=list(G1=list(V=diag(3), nu=0.002, fix=3)))  # With reduced models the residual covariance matrix should be fixed at zero.
  VD_SL_habit<-MCMCglmm(cbind(log_VD,log_SL,habit)~trait-1, nitt =100000,thin = 100, burnin=10000, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree, reduced=TRUE, data=dataT, prior=prior3, pr=TRUE, pl=TRUE, family=c("gaussian", "gaussian", "threshold"))

  RES_VDSLhabit <- VD_SL_habit$Liab[,(2*ntaxa+1):(3*ntaxa)]
  colnames(RES_VDSLhabit) <- tree$tip.label
  pred_vd_sl_habit <- apply(RES_VDSLhabit, 2, function(x) sum(x>0)/length(x))
  
  saveRDS(pred_vd_sl_habit,paste("/home/suman/repo/Sec_wood_analyses/Mar2020/random307/pred_vd_sl_habit", i, ".rds", sep=""))
  
  #data_pre <- select(threshold_data, animal, habit)
  data_pre$pred_vd_sl_habit <- pred_vd_sl_habit
  
  #data_pre$habit <- ifelse(data_pre$habit=="W", 1,0)
  reduced <- data_pre[data_pre$animal %in% taxa_remove,]
  probs_reduced_vd_sl_habit <- c((1-reduced$pred_vd_sl_habit[reduced$habit==0]),(reduced$pred_vd_sl_habit[reduced$habit==1]))
  
  
  rm(VD_SL_habit)
  rm(RES_VDSLhabit)
  
  ##########
  prior2=list(R=list(V=diag(2)*1e-15, fix=1), G=list(G1=list(V=diag(2), nu=0.002, fix=2)))  # With reduced models the residual covariance matrix should be fixed at zero.
  SL_habit<-MCMCglmm(cbind(log_SL,habit)~trait-1, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree, reduced=TRUE, data=dataT, prior=prior2, pr=TRUE, pl=TRUE, family=c("gaussian", "threshold"),  nitt =100000,thin = 100, burnin=10000)
  RES_SL <- SL_habit$Liab[,(ntaxa+1):(2*ntaxa)]
  colnames(RES_SL) <- tree$tip.label
  pred_SL <- apply(RES_SL, 2, function(x) sum(x>0)/length(x))
 
  saveRDS(pred_SL,paste("/home/suman/repo/Sec_wood_analyses/Mar2020/random307/pred_SL", i, ".rds", sep=""))
  
  #data_pre <- select(threshold_data, animal, habit)
  data_pre$pred_SL <- pred_SL
  
  #data_pre$habit <- ifelse(data_pre$habit=="W", 1,0)
  reduced <- data_pre[data_pre$animal %in% taxa_remove,]
  probs_reduced_sl_habit <- c((1-reduced$pred_SL[reduced$habit==0]),(reduced$pred_SL[reduced$habit==1]))
  
  rm(SL_habit)
  rm(RES_SL)
  
  ##########
  prior2=list(R=list(V=diag(2)*1e-15, fix=1), G=list(G1=list(V=diag(2), nu=0.002, fix=2)))  # With reduced models the residual covariance matrix should be fixed at zero.
  VD_habit<-MCMCglmm(cbind(log_VD,habit)~trait-1, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree, reduced=TRUE, data=dataT, prior=prior2, pr=TRUE, pl=TRUE, family=c("gaussian", "threshold"),  nitt =100000,thin = 100, burnin=10000)

  RES_VD <- VD_habit$Liab[,(ntaxa+1):(2*ntaxa)]
  colnames(RES_VD) <- tree$tip.label
  pred_VD <- apply(RES_VD, 2, function(x) sum(x>0)/length(x))
  
  saveRDS(pred_VD,paste("/home/suman/repo/Sec_wood_analyses/Mar2020/random307/pred_VD", i, ".rds", sep=""))
  
  #data_pre <- select(threshold_data, animal, habit)
  data_pre$pred_VD <- pred_VD
  
  #data_pre$habit <- ifelse(data_pre$habit=="W", 1,0)
  reduced <- data_pre[data_pre$animal %in% taxa_remove,]
  probs_reduced_VD_habit <- c((1-reduced$pred_VD[reduced$habit==0]),(reduced$pred_VD[reduced$habit==1]))
  
  rm(VD_habit)
  rm(RES_VD)
  
  ##########
  prior1=list(R=list(V=diag(1)*1e-15, fix=1), G=list(G1=list(V=diag(1), nu=0.002, fix=1)))
  habit <- MCMCglmm(habit~1, random=~animal, pedigree=tree, reduced=TRUE,  data=dataT, prior=prior1, family="threshold", nitt =100000,thin = 100, burnin=10000, pr=TRUE, pl=TRUE)
  RES_hab <- habit$Liab[,1:ntaxa]
  colnames(RES_hab) <- tree$tip.label
  pred_habit <- apply(RES_hab, 2, function(x) sum(x>0)/length(x))
  saveRDS(pred_habit,paste("/home/suman/repo/Sec_wood_analyses/Mar2020/random307/pred_habit", i, ".rds", sep=""))

  data_pre$pred_habit <- pred_habit
  
  #data_pre$habit <- ifelse(data_pre$habit=="W", 1,0)
  reduced <- data_pre[data_pre$animal %in% taxa_remove,]
  probs_reduced_habit <- c((1-reduced$pred_habit[reduced$habit==0]),(reduced$pred_habit[reduced$habit==1]))
  
  model_support <- cbind(probs_reduced_sl_vd_tmp_phe_habit, probs_reduced_VD_SL_logLowTmp_PP025_habit, probs_reduced_VD_SL_logLowTmp_PP099_habit, probs_reduced_vd_sl_Tmp_habit, probs_reduced_vd_sl_habit, probs_reduced_sl_habit,probs_reduced_VD_habit,probs_reduced_habit)
  
  saveRDS(data_pre,paste("/home/suman/repo/Sec_wood_analyses/Mar2020/random307/data_pre", i, ".rds", sep=""))
  saveRDS(model_support,paste("/home/suman/repo/Sec_wood_analyses/Mar2020/random307/model_support", i, ".rds", sep=""))
  
  
  
  rm(habit)
  rm(RES_hab)
  
  gc()
}






########################PlOTS########################################

md1 <- data.frame(readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/S4.4/random307/run1/model_support1.rds"))
md2 <- data.frame(readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/S4.4/random307/run1/model_support2.rds"))
md3 <- data.frame(readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/S4.4/random307/run1/model_support3.rds"))
md4 <- data.frame(readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/S4.4/random307/run1/model_support4.rds"))
md5 <- data.frame(readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/S4.4/random307/run1/model_support5.rds"))
md6 <- data.frame(readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/S4.4/random307/run2/model_support1.rds"))
md7 <- data.frame(readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/S4.4/random307/run2/model_support2.rds"))
md8 <- data.frame(readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/S4.4/random307/run2/model_support3.rds"))
md9 <- data.frame(readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/S4.4/random307/run2/model_support4.rds"))
md10 <- data.frame(readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/S4.4/random307/run2/model_support5.rds"))



mds <- list(md1, md2, md3, md4, md5, md6, md7, md8, md9, md10)

print(mds[1])

#############################
####PLOTS####################
#############################
pdffile = "S4.4.pdf"
pdf(file=pdffile, width = 11, height = 8.5)  

collist = list("sl_vd_phe_habit", "sl_vd_tmp_pp025_habit", "sl_vd_tmp_pp099_habit", "sl_vd_tmp_habit", "sl_vd_habit", "sl_habit", "vd_habit", "habit" )
for (md in mds){
par(mfrow=c(3,3))

  
  for (col in 1:ncol(md)) {
    hist(md[,col], main=collist[col], breaks = 50,  ylim=c(0,200))
    #hist(log(md[,col]), main=collist[col], breaks = 50,  ylim=c(0,200))
    
    legend_order <- matrix(1:5,ncol=1,byrow = TRUE)
    #legend("topleft",c(sprintf("mean = %.3f", mean(md[,col])), sprintf("median = %.3f", median(md[,col])), sprintf("prob <0.5 = %.3f", length(which(md[,col] < 0.5))/307), sprintf("prob>0.5<1.0 = %.3f", length(which(md[,col] > 0.50 & md[,col] < 1.0))/307), sprintf("prob=1 = %.3f", length(which(md[,col] == 1.00))/307)))[legend_order],
    legend("topleft",c(sprintf("mean prob. = %.2f", mean(md[,col])), sprintf("median prob. = %.2f", median(md[,col])),sprintf("per of data with prob <0.5. = %.2f", length(which(md[,col] < 0.5))/307), sprintf("per of data with prob>0.5<1.0 = %.2f", length(which(md[,col] > 0.50 & md[,col] < 1.0))/307), sprintf("per of data with prob=1 = %.2f", length(which(md[,col] == 1.00))/307) )[legend_order],
    bty="n", cex = 1.0,                
           ncol=1, xpd=TRUE)
    
  
  }
}

dev.off()
#############################

