rm(list=ls())
library(treeplyr)
library(castor)
library(phylopath)
library(ratematrix)
#library(SCATE.shortcourse)
library(phytools)
library(MCMCglmmRAM)
library(phytools)
library(bayou)
library(plyr)
library(treeplyr)
library(ape)
library(geiger)
require(dplyr)
library(taxonlookup)
library(doParallel)
library(corHMM)
library(ratematrix)
library(rethinking)


setwd("/home/suman/repo/Sec_wood_analyses/Mar2020")
tree <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/phylogeny")
dat <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/plant_trait_data")
#full_data <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/new_mydata")
#models <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/result5a")


dat <- filter(dat,  !is.na(habit))

dat <- select(dat, animal, habit, log_VD,logLowTmp, log_SL, phenology, phe_tmp )

rownames(dat) <- NULL
td <- make.treedata(tree, dat)

tree <- td$phy
tip_states <- td[["habit"]]
tip_states <- data.frame(tip_states)
colnames(tip_states) <- "state"

tip_states$state <- ifelse(tip_states$state == 0, "H", "W") 
tip_states$state <- ifelse(tip_states$state == "H", 1, 2) 

ntips <- length(tree$tip.label)
trait <- tip_states

match <- list()
mismatch <- list()

for(i in 1:ntips){
  tip <- tree$tip.label[i]

  #mismatch[[i]] <- "priorOU"
  
  
  input_tip_states <- trait
  input_tip_states[row.names(input_tip_states)==tip,]=NA
  
  #hsp = hsp_binomial(tree, input_tip_states$state,  max_STE=0.2)
  hsp = hsp_mk_model(tree, input_tip_states$state, Nstates =2 , rate_model="ER", Ntrials=2, Nthreads=2) 
  #hsp = hsp_mk_model(tree, input_tip_states$state, Nstates =2 , rate_model="ARD", Ntrials=2, Nthreads=2) 
  #saveRDS(hsp, "mk_predictions")
  
  estimated_tip_states = max.col(hsp$likelihoods[1:ntips,])
  #probs = cbind(hsp$P1,1-hsp$P1)
  #estimated_tip_states = max.col(probs[1:ntips,])
  #estimated_tip_states[probs[cbind(1:ntips,estimated_tip_states)]<0.2] = NA
  
  orgi_estimates <- trait
  orgi_estimates$estimated_states <- estimated_tip_states
  #orgi_estimates <- cbind(orgi_estimates, probs[1:ntips,])
  
  colnames(orgi_estimates) <- c("original_tip_states","esimated_tip_states")
  #colnames(orgi_estimates) <- c("original_tip_states","esimated_tip_states", "prob1", "prob2")
  
  if (orgi_estimates[i,1]!=orgi_estimates[i,2]) {
    print("mismatch")
    
    misrow <- data.frame(orgi_estimates[i,])
    misrow$per1 <- hsp$likelihoods[i,1]
    misrow$per2 <- hsp$likelihoods[i,2]
    misrow$i <- i
    mismatch[[i]] <- misrow
    
  } else{
    print("match")
    matchrow <- data.frame(orgi_estimates[i,])
    matchrow$per1 <- hsp$likelihoods[i,1]
    matchrow$per2 <- hsp$likelihoods[i,2]
    matchrow$i <- i
    match[[i]] <- matchrow
    
  }
  print("end of run")
  print(i)
  
}

#mismatch1 <- do.call(rbind, mismatch)
#match1 <- do.call(rbind, match)

#saveRDS(mismatch1, "mismatch1_ER")
#saveRDS(match1, "match1_ER")

#saveRDS(mismatch1, "mismatch1_hsp_binomial")
#saveRDS(match1, "match1_hsp_binomial")

#match1_ARD <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/match1_ARD")
#mismatch1_ARD <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/mismatch1_ARD")

match1_ER <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/match1_ER")
mismatch1_ER <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/mismatch1_ER")

match1 <- match1_ER
mismatch1 <- mismatch1_ER


taxa_remove <- rownames(mismatch1)

match1$esimated_tip_states <- 3

match_mismatch = rbind(match1, mismatch1)

match_mismatch$animal <- rownames(match_mismatch)
match_mismatch$original_tip_states <- as.factor(match_mismatch$original_tip_states)
match_mismatch$esimated_tip_states <- as.factor(match_mismatch$esimated_tip_states)

tip_states$animal <- rownames(tip_states)
gh <- left_join(tip_states, match_mismatch, by= 'animal')
rownames(gh) <- gh$animal 
head(gh)
gh$original_tip_states <- as.factor(gh$original_tip_states)
gh$esimated_tip_states <- as.factor(gh$esimated_tip_states)
summary(gh)

gh[gh$animal == 'Nicotiana_glauca', ]
gh[gh$animal == 'Euphorbia_dendroides', ]
gh[gh$animal == 'Lupinus_latifolius', ]
gh[gh$animal == 'Cornus_canadensis', ]
gh[gh$animal == 'Osteocarpum_acropterum', ]
gh[gh$animal == 'Lepechinia_calycina', ]




#td <- make.treedata(td$phy, gh)
#td$dat$original_tip_states <- as.factor(td$dat$original_tip_states)
#td$dat$esimated_tip_states <- as.factor(td$dat$esimated_tip_states)
#par(mar = c(0.1, 0.1, 0.1, 0.1))
#plot(td$phy, show.tip.label=FALSE, type="fan")
#plot(tree,  show.tip.label=TRUE)
#tiplabels(pch=22, bg=c("green", "red")[td[[1]]], col=c("green", "red")[td[[1]]], cex=1.4, offset = 0.06)
#tiplabels(pch=22, bg=c("green", "red")[td[[3]]], col=c("green", "red")[td[[3]]], cex=2.0, offset = 0.09)
#tiplabels(pch=22, bg=c("green4", "red", "white")[td[[4]]], col=c("green4", "red", "white")[td[[4]]], cex=2.5, offset = 3.0)




Lens_derived_woods<-read.csv("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/global_derived_woody_species_list.csv",header=TRUE, sep=",", row.names=NULL)
Lens_derived_woods <- Lens_derived_woods[,c(1,7)]
Lens_derived_woods$tax_name <- gsub(" ","_",Lens_derived_woods$tax_name)
Lens_derived_woods$woodtype <- "derived_woody_Lens"
colnames(Lens_derived_woods) <- c("animal", "maxheight", "woodtype")

#common_species <- intersect(dat$animal, Lens_derived_woods$animal)
common_species2 <- intersect(rownames(mismatch1_ER), Lens_derived_woods$animal)
common_species2 <- data.frame(common_species2)
common_species2$woodytype <- 2

mismatch1_ER$animal <- rownames(mismatch1_ER)
colnames(common_species2) <- c("animal", "woodtype")

mismatch1_ER_Lens2woody <- left_join(mismatch1_ER, common_species2, by= "animal")

mismatch1_ER_Lens2woody$woodtype[is.na(mismatch1_ER_Lens2woody$woodtype)] <- 1


##### MK HIDDEN STATE ################## MK HIDDEN STATE########################
Fast_Woody_corHMM <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/Fast_Woody_corHMM")
Fast_herbaceous_corHMM <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/Fast_herbaceous_corHMM")

#library(data.table)
#Fast_herbaceous_corHMM[Fast_herbaceous_corHMM$animal %like% "Hedyotis", ]
#Lens_derived_woods[Lens_derived_woods$animal %like% "Hedyotis", ]



#F_W_great70 <- filter(Fast_Woody_corHMM, X4>0.7)

#Fred <- read.delim(file="fw.txt")
#Fred$taxa <- as.character(Fred$taxa)
#common_s = setdiff( F_W_great70$animal, Fred$taxa)
#common_2 = setdiff( F_W_Dec1great70$animal, Fred$taxa)


#common_fastwoody <- intersect(Lens_derived_woods$animal, Fast_Woody_corHMM$animal)
common_fastwoody2 <- intersect(rownames(mismatch1_ER), Fast_Woody_corHMM$animal)
#common_fastwoody3 <- intersect(rownames(mismatch1_ER), Lens_derived_woods$animal)

#common_fastherb <-  intersect(Fast_herbaceous_corHMM$animal, Lens_derived_woods$animal)
common_fastherb2 <- intersect(rownames(mismatch1_ER),Fast_herbaceous_corHMM$animal)

common_fastwoody2 <- tbl_df(common_fastwoody2)
common_fastwoody2$state <- 2
colnames(common_fastwoody2) <- c("animal", "corHMMstate")

common_fastherb2 <- tbl_df(common_fastherb2)
common_fastherb2$state <- 1
colnames(common_fastherb2) <- c("animal", "corHMMstate")

corHMM_mismatch1 <-  bind_rows(common_fastherb2, common_fastwoody2)
mismatch1_ER_Lens2woody_corHMM <- left_join(mismatch1_ER_Lens2woody, corHMM_mismatch1, by= "animal")

mismatched_phylo <- make.treedata(td$phy, mismatch1_ER_Lens2woody_corHMM) 


par(mar = c(0.1, 0.1, 0.1, 0.1))
#plot(tree_mismatch$phy, show.tip.label=TRUE, cex= 0.65, type="fan", label.offset =11.0)
plot(mismatched_phylo$phy, show.tip.label=TRUE, cex= 0.25,  label.offset =4.0)
#edgelabels()

par(mar = c(0.1, 0.1, 0.1, 0.1))
#plot(tree,  show.tip.label=TRUE)
plot(mismatched_phylo$phy, show.tip.label=TRUE, cex= 0.25,  label.offset =4.0)
tiplabels(pch=21, bg=c("green4", "red")[mismatched_phylo[[1]]], col=c("green4", "red")[mismatched_phylo[[1]]], cex=0.5, offset = 0.1)
tiplabels(pch=21, bg=c("green4", "red")[mismatched_phylo[[2]]], col=c("green4", "red")[mismatched_phylo[[2]]], cex=0.5, offset = 1)
tiplabels(pch=21, bg=c("green4", "red")[mismatched_phylo[[7]]], col=c("green4", "red")[mismatched_phylo[[7]]], cex=0.5, offset = 2)
tiplabels(pch=21, bg=c("white", "orange")[mismatched_phylo[[6]]], col=c("white", "orange")[mismatched_phylo[[6]]], cex=0.5, offset = 3)


############################################################
######plot histogram MK ###
############################################################

head(match_mismatch)


hist_data <- match_mismatch
hist_data$animal <- rownames(hist_data)

hist_data <- left_join(select(dat, animal, habit), hist_data, by = "animal")
hist_data <- mutate(hist_data, corresp_mk_precentages = ifelse(hist_data$habit == 0, per1, per2))

head(hist_data)

hist(hist_data$corresp_mk_precentages)
#dev.off()

mean(hist_data$corresp_mk_precentages)
median(hist_data$corresp_mk_precentages)

############################################################
######plot histogram threshold ###
############################################################

LiabilityCrossValidation_1_100 <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/LiabilityCrossValidation_Habit-VD+SL_1_100.rds")
LiabilityCrossValidation_101_end <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/LiabilityCrossValidation_Habit-VD+SL_101_end.rds")

##threshold
RES <- cbind( LiabilityCrossValidation_1_100, LiabilityCrossValidation_101_end)
pred <- apply(RES, 2, function(x) sum(x>0)/length(x))
dat$pred <- pred
probs <- c((1-dat$pred[dat$habit==0]),(dat$pred[dat$habit==1]))

hist(probs)

mean(probs)
median(probs)
####
#datd <- dat[88:100,]

#1-datd$pred[datd$habit==0]



####plot MK and threshold histograms###
par(mfrow=c(1,2))
hist(hist_data$corresp_mk_precentages)
hist(probs)



#################################################################################################
#############################################################################################################
###THRESHOLD MODEL ##################THRESHOLD MODEL##########################
######################THRESHOLD MODEL##############THRESHOLD MODEL##############
#############################################################################################################
RES <- cbind( LiabilityCrossValidation_1_100, LiabilityCrossValidation_101_end)
pred <- apply(RES, 2, function(x) sum(x)/length(x))
dat$pred <- pred




LiabilityCrossValidation_1_100 <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/LiabilityCrossValidation_Habit-VD+SL_1_100.rds")
LiabilityCrossValidation_101_end <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/LiabilityCrossValidation_Habit-VD+SL_101_end.rds")

RES <- cbind( LiabilityCrossValidation_1_100, LiabilityCrossValidation_101_end)
colnames(RES) <- tree$tip.label


ntaxa <- length(tree$tip.label)
postburnin <- floor(0.3*nrow(RES)):nrow(RES)


cave <- function(x) {
  total_length <- length(x)
  less_than_zero <- length(which(x<0.0))/total_length
  greater_than_zero <- length(which(x>0.0))/total_length
  percentages <- cbind(less_than_zero, greater_than_zero )
  #return(max(less_than_zero,greater_than_zero ))
  return(percentages)
}




d.liab <- apply(RES, 2, cave)
habit_percentage <- d.liab
#colnames(habit_percentage) <- try_new_mydata$animal
habit_percentage <- t(habit_percentage)
habit_percentage <- data.frame(habit_percentage)
habit_percentage$animal <- rownames(habit_percentage)




habit_percentage <- left_join(habit_percentage, select(dat, animal, habit), by = "animal")
habit_percentage <- mutate(habit_percentage, corresp_threshold_precentages = ifelse(habit_percentage$habit == 0, X1, X2))
habit_percentage <- mutate( habit_percentage, estimated_threshold_state = ifelse(habit_percentage$X1>habit_percentage$X2, 1, 2))

habit_percentage$habit <- ifelse(habit_percentage$habit==0, 1, 2)

#habit_percentage <- saveRDS(habit_percentage, "threshold_habit_percentage.RDS")

threshold_match <- habit_percentage[habit_percentage$habit==habit_percentage$estimated_threshold_state,] 
threshold_mismatch <- habit_percentage[habit_percentage$habit!=habit_percentage$estimated_threshold_state,] 

#saveRDS(threshold_mismatch, "threshold_mismatch")

mk_mismatch <- mismatch1
mk_mismatch$animal <- rownames(mk_mismatch)
colnames(mk_mismatch)[2:4] <- c("esimated_tip_states_mk", "mk_herb_prob", "mk_woody_prob")


threshold_mismatch1 <- threshold_mismatch
#threshold_mismatch1$habit <- ifelse(threshold_mismatch1$habit == 0, 1, 2) 
#threshold_mismatch1$estimated_threshold_state <- ifelse(threshold_mismatch1$estimated_threshold_state == 0, 1, 2) 
colnames(threshold_mismatch1)[1:2] <- (c("liab<0pp", "liab>0pp"))
colnames(threshold_mismatch1)[6] <- (c("esimated_tip_states_threshold"))


mk_threshold_mismatch <- full_join(mk_mismatch, threshold_mismatch1, by ="animal")

common_mk_threshold <- intersect(rownames(mismatch1), threshold_mismatch$animal)
diff_common_mk_threshold <- setdiff(rownames(mismatch1), threshold_mismatch$animal)
diff_common_mk_threshold2 <- setdiff( threshold_mismatch$animal, rownames(mismatch1))



##unique mistmatch in threshold
diff_in_threshold <- threshold_mismatch1[threshold_mismatch1$animal %in% diff_common_mk_threshold2,]

##unique mistmatch in mk
diff_in_mk <- mk_mismatch[mk_mismatch$animal %in% diff_common_mk_threshold,]

#####Suman Neupane tested to here###


Lens_derived_woods<-read.csv("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/global_derived_woody_species_list.csv",header=TRUE, sep=",", row.names=NULL)
Lens_derived_woods <- Lens_derived_woods[,c(1,7)]
Lens_derived_woods$tax_name <- gsub(" ","_",Lens_derived_woods$tax_name)
Lens_derived_woods$woodtype <- "derived_woody_Lens"
colnames(Lens_derived_woods) <- c("animal", "maxheight", "woodtype")

#common_species <- intersect(dat$animal, Lens_derived_woods$animal)
common_species2 <- intersect(mk_threshold_mismatch$animal, Lens_derived_woods$animal)
common_species2 <- data.frame(common_species2)
common_species2$woodytype <- 2

#mismatch1_ER$animal <- rownames(mismatch1_ER)
colnames(common_species2) <- c("animal", "Lens_woodtype")
mk_threshold_mismatch_Lens2woody <- left_join(mk_threshold_mismatch, common_species2, by= "animal")
mk_threshold_mismatch_Lens2woody$Lens_woodtype[is.na(mk_threshold_mismatch_Lens2woody$Lens_woodtype)] <- 1

orginal_state <- select(dat, animal, habit)

orginal_state$habit <- ifelse(orginal_state$habit == 0, 1, 2) 

mismatch_mk_threshold_LensW <- left_join(mk_threshold_mismatch_Lens2woody, orginal_state, by = "animal")
mismatch_mk_threshold_LensW$habit.x <- NULL
mismatch_mk_threshold_LensW$i <- NULL
colnames(mismatch_mk_threshold_LensW)[11] <- "original_habit"

#saveRDS(mismatch_mk_threshold_LensW, "mismatch_mk_threshold_LensW")

td_mismatch_mk_threshold_LensW <- mismatch_mk_threshold_LensW[-c(3,4,6,7,8)]

td_mismatch_mk_threshold_LensW <- make.treedata(tree, td_mismatch_mk_threshold_LensW) 


par(mar = c(0.1, 0.1, 0.1, 0.1))
plot(td_mismatch_mk_threshold_LensW$phy, show.tip.label=TRUE, cex= 0.25,  label.offset =4.0)
tiplabels(pch=21, bg=c("green4", "red")[td_mismatch_mk_threshold_LensW[[5]]], col=c("green4", "red")[td_mismatch_mk_threshold_LensW[[5]]], cex=0.5, offset = 0.1)
tiplabels(pch=21, bg=c("green4", "red")[td_mismatch_mk_threshold_LensW[[2]]], col=c("green4", "red")[td_mismatch_mk_threshold_LensW[[2]]], cex=0.5, offset = 1)
tiplabels(pch=21, bg=c("green4", "red")[td_mismatch_mk_threshold_LensW[[3]]], col=c("green4", "red")[td_mismatch_mk_threshold_LensW[[3]]], cex=0.5, offset = 2)
tiplabels(pch=21, bg=c("white", "orange")[td_mismatch_mk_threshold_LensW[[4]]], col=c("white", "orange")[td_mismatch_mk_threshold_LensW[[4]]], cex=0.5, offset = 3)
text(x= 130, y = 310, cex= 0.8, adj = 0, "|original|MK|threshold|Lens|")

################################################
###### full plot with mk, threshold #########
#saveRDS(gh, "mk_estimates")

mk_estimates <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/mk_estimates")

mk_estimates<- select(mk_estimates, animal, state, original_tip_states, esimated_tip_states, per1, per2, i)
rownames(mk_estimates) <- NULL

td <- make.treedata(tree, mk_estimates)
td$dat$original_tip_states <- as.factor(td$dat$original_tip_states)
td$dat$esimated_tip_states <- as.factor(td$dat$esimated_tip_states)

t_match <- threshold_match
t_mismatch <- threshold_mismatch
#t_mismatch$estimated_threshold_state <- ifelse(threshold_mismatch$habit == 0, 1, 2) 
t_match$estimated_threshold_state <- 3
t_match_mismatch <- bind_rows(t_match, t_mismatch)
#t_match_mismatch = rbind(t_match, t_mismatch)

threshold_estimates <- select(t_match_mismatch, 3, 1,2,5,6)
colnames(threshold_estimates)[2:3] <- c("posterior_liab_<0per", "posterior_liab>0per")

mk_thres_estimates_full <- left_join(mk_estimates,threshold_estimates, by="animal")
colnames(mk_thres_estimates_full)[4:6 ] <- c("mk_predict", "mk_herb_percentage", "mk_woody_percentage")
#saveRDS(mk_thres_estimates_full, "mk_thres_estimates_full")

mk_thres_estimates_full <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/mk_thres_estimates_full")
mk_thres_estimates_full <- select(mk_thres_estimates_full, 2,3,4,11)

td_mk_threshold_full <- make.treedata(tree, mk_thres_estimates_full )

td_mk_threshold_full$dat$original_tip_states <- as.factor(td_mk_threshold_full$dat$original_tip_states)
td_mk_threshold_full$dat$mk_predict <- as.factor(td_mk_threshold_full$dat$mk_predict)
td_mk_threshold_full$dat$estimated_threshold_state <- as.factor(td_mk_threshold_full$dat$estimated_threshold_state)

par(mar = c(0.1, 0.1, 0.1, 0.1))
plot(td_mk_threshold_full$phy, show.tip.label=FALSE, type="fan")
tiplabels(pch=22, bg=c("green", "red")[td_mk_threshold_full[[1]]], col=c("green", "red")[td_mk_threshold_full[[1]]], cex=0.5, offset = 0.02)
tiplabels(pch=22, bg=c("green4", "red", "white")[td_mk_threshold_full[[2]]], col=c("green4", "red", "white")[td_mk_threshold_full[[2]]], cex=1.0, offset = 2.0)
tiplabels(pch=22, bg=c("green4", "red", "white")[td_mk_threshold_full[[3]]], col=c("green4", "red", "white")[td_mk_threshold_full[[3]]], cex=1.0, offset = 7.0)

######################################################################################################################################################
####COMPARING ACROSS DIFFERENT THRESHOLD TYPES#######
######################################################################################################################################################

# new_mydata <-full_data 
# nrow(new_mydata)
# 
# dat2 <- new_mydata
# dat2 <- within(dat2, rm(log_PP))
# 
# 
# nrow(dat)
# all.equal(dat,dat2)

mk_threshold_mismatch <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/mk_threshold_mismatch")



#threshold_data <- dat
threshold_data <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/new_mydata_twoPPtypes.RDS")
rownames(threshold_data) <- NULL

threshold_data <- data.frame(threshold_data)

taxa_remove <- mk_threshold_mismatch$animal
#taxa_remove <- threshold_mismatch$animal
threshold_data[threshold_data$animal %in% taxa_remove, ]$habit = NA
threshold_data$phenology <- ifelse(threshold_data$phenology == 1, "EV", "D") 
threshold_data$habit <- ifelse(threshold_data$habit == 1, "W", "H") 

threshold_data$phenology <- as.factor(threshold_data$phenology)
threshold_data$habit <- as.factor(threshold_data$habit)


prior6=list(R=list(V=diag(6)*1e-15, fix=1), G=list(G1=list(V=diag(6), nu=0.002)))  # With reduced models the residual covariance matrix should be fixed at zero.
VD_SL_phe_logLowTmp_habit<-MCMCglmm(cbind(log_SL, log_VD, logLowTmp, phe_tmp, phenology, habit)~trait-1, nitt =100000,thin = 100, burnin=10000, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree, reduced=TRUE, data=threshold_data, prior=prior6, pr=TRUE, pl=TRUE, family=c("gaussian","gaussian", "gaussian","gaussian", "threshold", "threshold"))
saveRDS(VD_SL_phe_logLowTmp_habit, file = "/home/suman/repo/Sec_wood_analyses/Mar2020/compare_thresholds/VD_SL_phe_logLowTmp_habit")


colnames(threshold_data)[5] <- "log_PP"
prior5=list(R=list(V=diag(5)*1e-15, fix=1), G=list(G1=list(V=diag(5), nu=0.002)))  # With reduced models the residual covariance matrix should be fixed at zero.
VD_SL_logLowTmp_PP025_habit<-MCMCglmm(cbind(log_SL, log_VD, logLowTmp, log_PP, habit)~trait-1, nitt =100000,thin = 100, burnin=10000, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree, reduced=TRUE, data=threshold_data, prior=prior5, pr=TRUE, pl=TRUE, family=c("gaussian","gaussian", "gaussian","gaussian",  "threshold"))
saveRDS(VD_SL_logLowTmp_PP025_habit, file = "/home/suman/repo/Sec_wood_analyses/Mar2020/compare_thresholds/VD_SL_logLowTmp_PP025_habit")



prior4=list(R=list(V=diag(4)*1e-15, fix=1), G=list(G1=list(V=diag(4), nu=0.002, fix=4)))  # With reduced models the residual covariance matrix should be fixed at zero.
VD_SL_logLowTmp_habit<-MCMCglmm(cbind(log_VD,log_SL,logLowTmp , habit)~trait-1, nitt =100000,thin = 100, burnin=1000, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree, reduced=TRUE, data=threshold_data, prior=prior4, pr=TRUE, pl=TRUE, family=c("gaussian", "gaussian",  "gaussian", "threshold"))
saveRDS(VD_SL_logLowTmp_habit, file = "/home/suman/repo/Sec_wood_analyses/Mar2020/compare_thresholds/VD_SL_logLowTmp_habit")


prior3=list(R=list(V=diag(3)*1e-15, fix=1), G=list(G1=list(V=diag(3), nu=0.002, fix=3)))  # With reduced models the residual covariance matrix should be fixed at zero.
VD_SL_habit<-MCMCglmm(cbind(log_VD,log_SL,habit)~trait-1, nitt =100000,thin = 100, burnin=1000, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree, reduced=TRUE, data=threshold_data, prior=prior3, pr=TRUE, pl=TRUE, family=c("gaussian", "gaussian", "threshold"))
saveRDS(VD_SL_habit, file = "/home/suman/repo/Sec_wood_analyses/Mar2020/compare_thresholds/predict_VD_SL_habit_may2020_2")


prior2=list(R=list(V=diag(2)*1e-15, fix=1), G=list(G1=list(V=diag(2), nu=0.002, fix=2)))  # With reduced models the residual covariance matrix should be fixed at zero.
SL_habit<-MCMCglmm(cbind(log_SL,habit)~trait-1, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree, reduced=TRUE, data=threshold_data, prior=prior2, pr=TRUE, pl=TRUE, family=c("gaussian", "threshold"),  nitt =100000,thin = 100, burnin=1000)
saveRDS(SL_habit, file ='/home/suman/repo/Sec_wood_analyses/Mar2020/compare_thresholds/predict_SL_habit_may2020')


prior2=list(R=list(V=diag(2)*1e-15, fix=1), G=list(G1=list(V=diag(2), nu=0.002, fix=2)))  # With reduced models the residual covariance matrix should be fixed at zero.
VD_habit<-MCMCglmm(cbind(log_VD,habit)~trait-1, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree, reduced=TRUE, data=threshold_data, prior=prior2, pr=TRUE, pl=TRUE, family=c("gaussian", "threshold"),  nitt =100000,thin = 100, burnin=1000)
saveRDS(VD_habit, file ='/home/suman/repo/Sec_wood_analyses/Mar2020/compare_thresholds/predict_VD_habit_may2020')

prior1=list(R=list(V=diag(1)*1e-15, fix=1), G=list(G1=list(V=diag(1), nu=0.002, fix=1)))
habit <- MCMCglmm(habit~1, random=~animal, pedigree=tree, reduced=TRUE,  data=threshold_data, prior=prior1, family="threshold", nitt =100000,thin =100, burnin=1000, pr=TRUE, pl=TRUE)
saveRDS(habit, file = "/home/suman/repo/Sec_wood_analyses/Mar2020/compare_thresholds/predict_habit_may2020")


LiabilityCrossValidation_1_100 <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/LiabilityCrossValidation_Habit-VD+SL_1_100.rds")
LiabilityCrossValidation_101_end <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/LiabilityCrossValidation_Habit-VD+SL_101_end.rds")

##histograms
RES_SL_habit <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/predict_SL_habit_may2020")
RES_SL <- RES_SL_habit$Liab[,(ntaxa+1):(2*ntaxa)]
colnames(RES_SL) <- tree$tip.label
pred_SL <- apply(RES_SL, 2, function(x) sum(x>0)/length(x))

tested_taxa <- dat
tested_taxa$pred <- pred_SL
tested_taxa <- tested_taxa[tested_taxa$animal %in% taxa_remove, ]
probs_SL <- c((1-tested_taxa$pred[tested_taxa$habit==0]),(tested_taxa$pred[tested_taxa$habit==1]))
hist(log(probs_SL))

tested_taxa[tested_taxa$animal=="Clematis_hexapetala",]


RES_VD_habit <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/predict_VD_habit_may2020")
RES_VD <- RES_VD_habit$Liab[,(ntaxa+1):(2*ntaxa)]
colnames(RES_VD) <- tree$tip.label
pred_VD <- apply(RES_VD, 2, function(x) sum(x>0)/length(x))

tested_taxa <- dat
tested_taxa$pred <- pred_VD
tested_taxa <- tested_taxa[tested_taxa$animal %in% taxa_remove, ]
probs_VD <- c((1-tested_taxa$pred[tested_taxa$habit==0]),(tested_taxa$pred[tested_taxa$habit==1]))
hist(log(probs_VD))
tested_taxa[tested_taxa$animal=="Clematis_hexapetala",]


RES_habit <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/predict_habit_may2020")
RES_hab <- RES_habit$Liab[,1:ntaxa]
colnames(RES_hab) <- tree$tip.label
pred_habit <- apply(RES_hab, 2, function(x) sum(x>0)/length(x))

tested_taxa <- dat
tested_taxa$pred <- pred_habit
tested_taxa <- tested_taxa[tested_taxa$animal %in% taxa_remove, ]
probs_hab <- c((1-tested_taxa$pred[tested_taxa$habit==0]),(tested_taxa$pred[tested_taxa$habit==1]))
hist(log(probs_hab))
tested_taxa[tested_taxa$animal=="Clematis_hexapetala",]



RES_VD_SL_habit <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/predict_VD_SL_habit_may2020")
RES_VDSLhabit <- RES_VD_SL_habit$Liab[,(2*ntaxa+1):(3*ntaxa)]
colnames(RES_VDSLhabit) <- tree$tip.label
pred_vd_sl_habit <- apply(RES_VDSLhabit, 2, function(x) sum(x>0)/length(x))

tested_taxa <- dat
tested_taxa$pred <- pred_vd_sl_habit
tested_taxa <- tested_taxa[tested_taxa$animal %in% taxa_remove, ]
probs_VD_SL_habit_1 <- c((1-tested_taxa$pred[tested_taxa$habit==0]),(tested_taxa$pred[tested_taxa$habit==1]))
hist(log(probs_VD_SL_habit_1))
tested_taxa[tested_taxa$animal=="Clematis_hexapetala",]


comp_thresholds4 <- select(dat, animal, habit)
comp_thresholds4$pred_vdslhabit_wper <- pred_vd_sl_habit
comp_thresholds4 <- comp_thresholds4[comp_thresholds4$animal %in% taxa_remove, ]
#comp_thresholds4$pred_vdslhabit_hper <- 1-comp_thresholds4$pred_vd_sl_habit
comp_thresholds4$pred_vdslhabit_hper <- 1-comp_thresholds4$pred_vdslhabit_wper ##suman channged May 11, 2024

comp_thresholds4 <- mutate(comp_thresholds4, estimated_state_vd_sl_habit = ifelse(comp_thresholds4$pred_vdslhabit_hper>comp_thresholds4$pred_vdslhabit_wper, 0, 1))

RES_VD_SL_habit <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/predict_VD_SL_habit_may2020_2")
RES_VDSLhabit <- RES_VD_SL_habit$Liab[,(2*ntaxa+1):(3*ntaxa)]
colnames(RES_VDSLhabit) <- tree$tip.label
pred_vd_sl_habit <- apply(RES_VDSLhabit, 2, function(x) sum(x>0)/length(x))

tested_taxa <- dat
tested_taxa$pred <- pred_vd_sl_habit
tested_taxa <- tested_taxa[tested_taxa$animal %in% taxa_remove, ]
probs_VD_SL_habit_2 <- c((1-tested_taxa$pred[tested_taxa$habit==0]),(tested_taxa$pred[tested_taxa$habit==1]))
hist(log(probs_VD_SL_habit_2))
tested_taxa[tested_taxa$animal=="Clematis_hexapetala",]


Res_VD_SL_logLowTmp_habit  <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/VD_SL_logLowTmp_habit")
RES_VDSLTmphabit <- Res_VD_SL_logLowTmp_habit$Liab[,(3*ntaxa+1):(4*ntaxa)]
colnames(RES_VDSLTmphabit) <- tree$tip.label
pred_vd_sl_Tmp_habit <- apply(RES_VDSLTmphabit, 2, function(x) sum(x>0)/length(x))

tested_taxa <- dat
tested_taxa$pred <- pred_vd_sl_Tmp_habit
tested_taxa <- tested_taxa[tested_taxa$animal %in% taxa_remove, ]
probs_vd_sl_Tmp_habit <- c((1-tested_taxa$pred[tested_taxa$habit==0]),(tested_taxa$pred[tested_taxa$habit==1]))
hist(log(probs_vd_sl_Tmp_habit))
tested_taxa[tested_taxa$animal=="Clematis_hexapetala",]



Res_VD_SL_logLowTmp_PP025_habit <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/VD_SL_logLowTmp_PP025_habit")
RES_VD_SL_logLowTmp_PP025_habit <- Res_VD_SL_logLowTmp_PP025_habit$Liab[,(4*ntaxa+1):(5*ntaxa)]
colnames(RES_VD_SL_logLowTmp_PP025_habit) <- tree$tip.label
pred_VD_SL_logLowTmp_PP025_habit <- apply(RES_VD_SL_logLowTmp_PP025_habit, 2, function(x) sum(x>0)/length(x))

tested_taxa <- dat
tested_taxa$pred <- pred_VD_SL_logLowTmp_PP025_habit
tested_taxa <- tested_taxa[tested_taxa$animal %in% taxa_remove, ]
probs_VD_SL_logLowTmp_PP025_habit <- c((1-tested_taxa$pred[tested_taxa$habit==0]),(tested_taxa$pred[tested_taxa$habit==1]))
hist(log(probs_VD_SL_logLowTmp_PP025_habit))
tested_taxa[tested_taxa$animal=="Clematis_hexapetala",]



Res_VD_SL_phe_logLowTmp_habit  <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig6/VD_SL_phe_logLowTmp_habit")
RES_VDSLTmpPhehabit <- Res_VD_SL_phe_logLowTmp_habit$Liab[,(5*ntaxa+1):(6*ntaxa)]
colnames(RES_VDSLTmpPhehabit) <- tree$tip.label
pred_vd_phe_sl_Tmp_habit <- apply(RES_VDSLTmpPhehabit, 2, function(x) sum(x>0)/length(x))

tested_taxa <- dat
tested_taxa$pred <- pred_vd_phe_sl_Tmp_habit
tested_taxa <- tested_taxa[tested_taxa$animal %in% taxa_remove, ]
probs_vd_phe_sl_Tmp_habit <- c((1-tested_taxa$pred[tested_taxa$habit==0]),(tested_taxa$pred[tested_taxa$habit==1]))
hist(log(probs_vd_phe_sl_Tmp_habit))
tested_taxa[tested_taxa$animal=="Clematis_hexapetala",]




par(mfrow=c(2,3))
hist(log(probs_hab))
hist(log(probs_SL))
hist(log(probs_VD))
hist(log(probs_VD_SL_habit_1))
hist(log(probs_vd_sl_Tmp_habit))
hist(log(probs_vd_phe_sl_Tmp_habit))

probs <- data.frame(probs_hab,probs_SL, probs_VD, probs_VD_SL_habit_1, probs_vd_sl_Tmp_habit, probs_vd_phe_sl_Tmp_habit)


#############################
####PLOTS####################
#############################
pdffile = "Figure6_histogram.pdf"

pdf(file=pdffile, width = 11, height = 8.5)  
collist = list("NULL", "habit_SL", "habit_VD", "habit_VD_SL", "habit_VD_SL_tmp", "habit_VD_SL_tmp_phe")
  par(mfrow=c(2,3))
  
  for (col in 1:ncol(probs)) {
    hist(log(probs[,col]), main=collist[col], breaks = 50, ylim=c(0,40))

    legend_order <- matrix(1:5,ncol=1,byrow = TRUE)
    legend("topleft",c(sprintf("mean = %.2f", mean(probs[,col])), sprintf("median = %.2f", median(probs[,col])),sprintf("prob <0.5 = %.2f", length(which(probs[,col] < 0.5))/307), sprintf("prob>0.5<1.0 = %.2f", length(which(probs[,col] > 0.50 & probs[,col] < 1.0))/307), sprintf("prob=1 = %.2f", length(which(probs[,col] == 1.00))/307) )[legend_order],
    #legend("topleft",c(sprintf("mean = %.2f", mean(probs[,col])), sprintf("median = %.2f", median(probs[,col])),sprintf("prob <0.5 = %.4f", length(which(probs[,col] < 0.5))/307), sprintf("prob>0.5<1.0 = %.4f", length(which(probs[,col] > 0.50 & probs[,col] < 1.0))/307), sprintf("prob=1 = %.4f", length(which(probs[,col] == 1.00))/307) )[legend_order],
                  bty="n", cex = 1.0,                
           ncol=1, xpd=TRUE)
    
    
  }

dev.off()


pdf("Figure6_piecharts.pdf")

par(mfrow=c(3,2))

Null <- c(67, 32, 1)
labels <- c("prob<0.5", "prob>0.5<1.0", "prob = 1")
pie(Null,labels, col= c("red", "green", "green4"))

habit_SL <- c(62, 37, 1)
labels <- c("prob<0.5", "prob>0.5<1.0", "prob = 1")
pie(habit_SL,labels, col= c("red", "green", "green4"))

habit_VD <- c(67, 32, 1)
labels <- c("prob<0.5", "prob>0.5<1.0", "prob = 1")
pie(habit_VD,labels, col= c("red", "green", "green4"))

habit_VD_SL <- c(64, 33, 3)
labels <- c("prob<0.5", "prob>0.5<1.0", "prob = 1")
pie(habit_VD,labels, col= c("red", "green", "green4"))

habit_VD_SL_tmp <- c(51, 47, 2)
labels <- c("prob<0.5", "prob>0.5<1.0", "prob = 1")
pie(habit_VD_SL_tmp,labels, col= c("red", "green", "green4"))

dev.off()

#############################
#############################
