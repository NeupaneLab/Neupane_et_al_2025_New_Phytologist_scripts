rm(list=ls())
library(phytools)
library(bayou)
library(plyr)
#install.packages("rlang")

library(treeplyr)
library(ape)
library(geiger)
require(dplyr)

install.packages("taxonlookup")
install.packages("miniUI")
install.packages("devtools")
devtools::install_github("ropenscilabs/datastorr")
devtools::install_github("wcornwell/taxonlookup")
library(taxonlookup)
library(doParallel)
library(corHMM)
#install.packages('MCMCglmmRAM')
library(MCMCglmmRAM)
library(ratematrix)

#devtools::install_github("stan-dev/cmdstanr", build_vignettes = TRUE)
library(cmdstanr)
#cmdstanr::install_cmdstan()
#devtools::install_github("rmcelreath/rethinking")

#install.packages("rlang")

library(rethinking)
library(ggplot2)
#install.packages('ggplot2')
#install.packages("ggpubr")
library(ggpubr)
library(data.table)
#install.packages("curl")



##################################################################################################################
#getting the data file
##################################################################################################################
tax <- taxonlookup::plant_lookup()

#_#Read tree
#setwd("/home/suman/repo/Sec_wood_analyses/July25")
GBMBphylo<-read.newick("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/GBMB.tre")

detach("package:treeplyr", unload = TRUE) ## RUN THIS IF multi2di DOESEN'T WORK

tree <- multi2di(reorder(GBMBphylo, 'postorder'))
tree$edge.length[tree$edge.length==0] <- .Machine$double.eps

require(treeplyr)

#_# import growth form
growth_form<-read.table("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/GlobalWoodinessDatabase_Zanne_2014.txt",header=TRUE, sep=",", row.names=NULL)
growth_form$gs<-gsub(" ","_",growth_form$gs)
growth_form <- growth_form[, c(1, 2)]

#_# make tree-trait (habit) data with only eudicots
td <- make.treedata(tree, growth_form)
td$dat$genus <- unname(sapply(td$phy$tip.label, function(x) strsplit(x, "_")[[1]][1]))
td$dat <- dplyr::left_join(td$dat, tax)
td_angiosperm <- filter(td, group=="Angiosperms")

Angiosperm_orders <- c(unique(td_angiosperm$dat$order))
non_eudicots_inc_Ceratophyllales <- c("Ceratophyllales","Zingiberales", "Commelinales", "Poales", "Arecales",
                                      "Asparagales", "Liliales", "Pandanales", "Dioscoreales",  "Petrosaviales", "Alismatales" ,
                                      "Acorales", "Piperales", "Canellales", "Laurales", "Magnoliales", "Chloranthales", "Austrobaileyales",
                                      "Nymphaeales", "Amborellales")

td_non_eudicots_inc_Ceratophyllales <- filter(td_angiosperm, (order %in%  non_eudicots_inc_Ceratophyllales))

#td_non_eudicots_inc_Ceratophyllales_tips <- td_non_eudicots_inc_Ceratophyllales$phy$tip.label

td_eudicots <- filter(td_angiosperm, !(order %in%  non_eudicots_inc_Ceratophyllales))

td_eudicots <- filter(td_eudicots, !(woodiness == "variable"))

#td_angiosperm <- filter(td_angiosperm, !(woodiness == "variable"))
td_eudicots$dat$woodiness <- factor(td_eudicots$dat$woodiness, levels=c("W", "H"))

#td_angiosperm$dat$woodiness <- factor(td_angiosperm$dat$woodiness, levels=c("W", "H"))


woodiness <- data.frame(td_eudicots[["woodiness"]])

#woodiness <- data.frame(td_angiosperm[["woodiness"]])


woodiness <- cbind(rownames(woodiness), woodiness) 
rownames(woodiness) <- NULL
colnames(woodiness) <- c("species", "habit")

##################################################################################################################
#corHMM reconstructions
##################################################################################################################

###########################################
######corHMM only2 states ######Apr 11 2024
############################################
data <- dplyr::tbl_df(td_eudicots[[1]])
data$value <- revalue(data$value, c("H" = 1, "W" = 2))

dat <- data %>%
  select(species, value)


marginal_root_01pp <- corHMM(phy = td_eudicots$phy, data = data.frame(dat), rate.cat =1,  node.states="marginal", p=NULL, root.p=c(0,1),  ip=NULL, nstarts=10,
                             n.cores=10)

saveRDS(marginal_root_01pp, "/home/suman/repo/Sec_wood_analyses/2024_Apr_11/marginal_root_01pp")

##get corHMM reconstructions
###only2 states
#pp_01 <- readRDS("/home/suman/repo/Sec_wood_analyses/Nov20/withouthiddentraits/marginal_root_01pp_b")
#pp_01 <- readRDS("/home/suman/repo/Sec_wood_analyses/2024_Apr_11/marginal_root_01pp")
#pp_01 <- marginal_root_01pp

pp_01 <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/marginal_root_01pp_b")
phy_01.map <- pp_01$phy
phy_01 <- mergeSimmap(phy_01.map, drop.regimes=TRUE)
prob.mat_01 <- pp_01$tip.states
class(phy_01)
rownames(prob.mat_01) <- phy_01$tip.label
colnames(prob.mat_01) <- 1:2

Q_01 <- pp_01$solution
Q_01[is.na(Q_01)] <- 0
#Q[1,1] <- -1*sum(Q[1,]) - sum(Q[1,])
diag(Q_01) <- -1*apply(Q_01, 1, sum)
apply(Q_01,1,sum)
rownames(Q_01) <- colnames(Q_01) <- 1:2
#rownames(Q_01) <- colnames(Q_01) <- c('H','W')


###########################################
######Run simmap on only 2 states ######Apr 11 2024
############################################

dat <- td_eudicots[["woodiness"]]
dat <- revalue(dat, c("H" = 1, "W" = 2))
phy_01 <- phy.map
strees <- list()
i = length(strees)
library(foreach)
library(doParallel)
registerDoParallel(cores=10)

strees <- foreach(i=1:100) %dopar% {
  
  #make.simmap(phy_01, x=prob.mat_01, nsim=1, Q=Q_01, pi=c(0,1))
  
  strees <-   make.simmap(phy_01, dat, nsim=1, Q=Q_01, pi=c(0,1))
  
}
saveRDS(strees, "/home/suman/repo/Sec_wood_analyses/2024_Apr_11/Apr12_2024_two_states_witout.RDS")



############################################
######corHMM 4 (hidden) states ######Apr 11 2024
### 4 states (observed + hidden)
############################################ START
#remove.packages("corHMM")


data <- dplyr::tbl_df(td_eudicots[[1]])
data$value <- revalue(data$value, c("H" = 0, "W" = 1))

data$species <- td_eudicots$phy$tip.label


dat <- data %>%
  select(species, value)
dat$value <- as.factor(dat$value)

dat$value <- ifelse(dat$value == 1, "H", ifelse(dat$value == 2, "W", dat$value))

marginal_root_0100pp <- corHMM(corhmmtree, data.frame(dat), rate.cat =2,  node.states="marginal", optim.method=c("subplex"), p=NULL, root.p=c(0,1,0,0),  ip=NULL, nstarts=10,n.cores=10, sann.its=5000, diagn=FALSE)

#saveRDS(marginal_root_0100pp, "marginal_root_0100pp")


##get corHMM reconstructions
#pp_02 <- readRDS("/home/suman/repo/Sec_wood_analyses/Nov20/withouthiddentraits/marginal_root_0100pp")

pp_02 <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/marginal_root_0100pp")

phy_02.map <- pp_02$phy
phy_02 <- mergeSimmap(phy_02.map, drop.regimes=TRUE)
prob.mat_02 <- pp_02$tip.states
class(phy_02)
rownames(prob.mat_02) <- phy_02$tip.label
colnames(prob.mat_02) <- 1:4


Q_02 <- pp_02$solution
Q_02[is.na(Q_02)] <- 0
#Q[1,1] <- -1*sum(Q[1,]) - sum(Q[1,])
diag(Q_02) <- -1*apply(Q_02, 1, sum)
apply(Q_02,1,sum)
rownames(Q_02) <- colnames(Q_02) <- 1:4


#######################################################################
#################try START####################################################

data_test <-woodiness
random_indices <- sample(nrow(data_test), 1000)

# Use these indices to subset the data frame
sampled_data <- data_test[random_indices, ]

# Display the sampled data
head(sampled_data)



sampled_data$habit <- revalue(sampled_data$habit, c("H" = 0, "W" = 1))


td_test <- make.treedata(td_eudicots$phy, sampled_data)

dat_t <- data.frame(td_test[[1]])

dat_t$species <- rownames(dat_t)

rownames(dat_t) <- NULL
names(dat_t)[1] <- 'habit'

dat_t <- select(dat_t, species, habit )

head(dat_t)
dat_t$habit <- as.factor(dat_t$habit)

no_tips_start1 <- Sys.time()
marginal_root_0100pp_test1 <- corHMM(td_test$phy, dat_t, rate.cat =2,  node.states="marginal", get.tip.states = TRUE, p=NULL, root.p=c(0,1,0,0),  ip=NULL, nstarts=1,n.cores=1)
no_tips_end1 <- Sys.time()






#################try END ############################################
#####################################################################

##########################################################
######Run simmap on 4 (corHMM/hidden rate) states ####Apr 11 2024
##########################################################


strees <- list()
i = length(strees)
library(foreach)
library(doParallel)
registerDoParallel(cores=10)
strees <- foreach(i=1:100) %dopar% {
#make.simmap(phy, x=prob.mat, nsim=1, Q=Q, pi=c(0,1,0,0))
  strees <-   make.simmap(phy_02, x=prob.mat_02, nsim=1, Q=Q_02, pi=c(0,1, 0, 0))
  
 # strees <-   make.simmap(phy_02, dat, nsim=1, Q=Q_02, pi=c(0,1, 0, 0))
  
}

saveRDS(strees, "/home/suman/repo/Sec_wood_analyses/2024_Apr_11/Apr12_2024_four_states_witout.RDS")



#simmaps <- readRDS("simmaps_Nov19_2019.RDS")
#plotSimmap(simmaps[[1]], ftype="off")
#pdf("simmaps_Jun14.pdf")
#par(mfrow=c(3,3))
#lapply(simmaps, function(x) plotSimmap(x, ftype="off"))
#dev.off()


################################################################################################################
#primary state detector from Simmap recontructions
################################################################################################################
#' Function to detect whether each tip spent any time in alternative states given a stochastic map
#' @param smap A simmap
#' @param changestates A character vector of the states that count as a change (i.e. NOT a primary state)
#' @description This function looks at the root state of the stochastic map and sets this as the primary state. 
#' It then asks if each lineage every transitions to one of the changestates. If the changestates are unspecified, 
#' then all states besides the root state are considered changestates. 
primaryStateDetector <- function(smap, changestates = NULL){
  smap <- reorderSimmap(smap, "postorder")
  ntip <- length(smap$tip.label)
  dum <- setNames(rep(1, ntip), smap$tip.label)
  cache <- bayou:::.prepare.ou.univariate(smap, dum)
  rootedge <- which(smap$edge[,1]==ntip+1)
  rootstate <- unique(names(sapply(smap$maps[rootedge], function(x) x[1])))
  if(length(rootstate)>1) stop("Root state ambiguous, ill-formed stochastic map?")
  possiblestates <- unique(names(unlist(smap$maps)))
  if(is.null(changestates)){
    changestates <- possiblestates[!(possiblestates %in% rootstate)]
  }
  histories <- lapply(1:ntip, function(x) names(unlist(smap$maps[which(cache$branchtrace[x,]==1)])))
  secondary <- sapply(histories, function(x) any(x %in% changestates))
  primary <- !secondary
  primary <- setNames(primary, smap$tip.label)
  return(list(primary=primary, histories=histories, rootstate=rootstate))
  #return(list(primary=primary, histories=histories))
  
}

recodeSimmapTree <- function(tree){
  simmap <- tree
  regnames <- lapply(simmap$maps, names)
  regnames_recode <- lapply(regnames, function(x) recode(x, '1'="H", '2'="W", '3'="H", '4'="W"))
  regnames_recode <- lapply(regnames_recode, function(x) recode(x, 'H'="1", 'W'="2"))
  
  new_tree <- simmap
  new_tree$maps <- lapply(1:length(new_tree$maps), function(x){names(new_tree$maps[[x]]) <- regnames_recode[[x]]; new_tree$maps[[x]]})
  return(new_tree)
  
}

#tree <- sim.bdtree(b=1, d=0, stop="taxa", n=20, seed=1)
#q <- matrix(0.1, ncol=4, nrow=4)
#diag(q) <- -0.3
#set.seed(1)
#dat <- geiger::sim.char(tree, par=q, nsim=1, model="discrete", )[,,1]
#smap <- make.simmap(tree, dat)

##########################################################################################################################
#primary state detector from Simmap recontructions for simmap reconstruction under 4 (hidden) states and   MK (2-state) models

##4states
##get 100 simmap reconstructions
#simmaps_4states <- readRDS("~/../../media/HDSSD1/suman/Nov20/with_withouthiddentraits_Dec4/simmaps_2019_fourstates_Dec4_b.RDS")
simmaps_4states <- readRDS("~/../../media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/simmaps_2019_fourstates_Dec4_b.RDS")


##2states
##get 100 simmap reconstructions
#simmaps_2states <- readRDS("/home/suman/repo/Sec_wood_analyses/Nov20/withouthiddentraits/Dec3_2019_twostates_witout.RDS")

simmaps_2states <- readRDS("~/../../media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/Dec3_2019_twostates_witout.RDS")


###################################
# see above (#primary state detector from Simmap recontructions)

Sec_wood_infer <- simmaps_4states[[1]]
#Sec_wood_infer <- simmaps_2states[[1]]

Sec_wood_infer <- Sec_wood_infer$tip.label
Sec_wood_infer <- data.frame(Sec_wood_infer)

for(i in 1:100) {                                   # Head of for-loop
  #new <- rep(i, nrow(data))                       # Create new column
  tr  <- simmaps_4states[[i]]
  smap <-  recodeSimmapTree(tr)
  
  #new <- primaryStateDetector(smap, changestates=c("2"))
  #new <- primaryStateDetector(smap, changestates= c("4"))
  new <- primaryStateDetector(smap, changestates= NULL)
  
  Sec_wood_infer[ , ncol(Sec_wood_infer) + 1] <- new$primary                  # Append new column
  colnames(Sec_wood_infer)[ncol(Sec_wood_infer)] <- paste0("is_primary", i)  # Rename column name
  print(new$rootstate)
  print(i)
  
  
}

##Results from the primaryStateDetector
#saveRDS(Sec_wood_infer, "/home/suman/repo/Sec_wood_analyses/Nov20/withouthiddentraits/Sec_wood_infer_2states_71_100.RDS")


##2states
#Sec_wood_infer_1_70 <- readRDS("/home/suman/repo/Sec_wood_analyses/Nov20/withouthiddentraits/Sec_wood_infer_2states.RDS")
#Sec_wood_infer_71_100 <- readRDS("/home/suman/repo/Sec_wood_analyses/Nov20/withouthiddentraits/Sec_wood_infer_2states_71_100.RDS")
#Sec_wood_infer <- left_join(Sec_wood_infer_1_70, Sec_wood_infer_71_100, by= 'Sec_wood_infer')

##4states
#Sec_wood_infer_1_50 <- readRDS("/home/suman/repo/Sec_wood_analyses/final_scripts_Jul2021/primarystateDetector_output/Sec_wood_infer_4states_1_50recons.RDS")
#Sec_wood_infer_51_100 <- readRDS( "/home/suman/repo/Sec_wood_analyses/final_scripts_Jul2021/primarystateDetector_output/Sec_wood_infer_4states_recoded_2_51_100recons.RDS")

##################################################################################################################
#run MCMCglmm for habit trait liabilities without covariances Apr 2024
#################################################################################################################

###get data################################## 
data_test<- data.frame(td_eudicots[['woodiness']])
#woodiness <- cbind(rownames(woodiness), woodiness) 
data_test <- cbind(rownames(data_test), data_test) 
rownames(data_test) <- NULL
colnames(data_test) <- c("species", "habit")
data_test$habit <- factor(data_test$habit, levels=c("W", "H"))

#woodiness_coundit_data$animal <- factor(td_eudicots$phy$tip.label)
data_test$animal <- factor(td_eudicots$phy$tip.label)

#td_eudicots$dat$woodiness <- factor(td_eudicots$dat$woodiness, levels=c("W", "H"))
#woodiness <- data.frame(td_eudicots[["woodiness"]])
data_mcmcglmm<- data.frame(td_eudicots[['woodiness']])
#woodiness <- cbind(rownames(woodiness), woodiness) 
data_mcmcglmm <- cbind(rownames(data_mcmcglmm), data_mcmcglmm) 
rownames(data_mcmcglmm) <- NULL
colnames(data_mcmcglmm) <- c("species", "habit")
data_mcmcglmm$habit <- factor(data_mcmcglmm$habit, levels=c("W", "H"))
#woodiness_coundit_data$animal <- factor(td_eudicots$phy$tip.label)
data_mcmcglmm$animal <- factor(td_eudicots$phy$tip.label)

###get tree and and confirm/force ultrametric

tre_mcmcglmm <- pp_01$phy
tre_mcmcglmm$node.label <- NULL

force.ultrametric<-function(tre_mcmcglmm,method=c("nnls","extend")){
  method<-method[1]
  if(method=="nnls") tre_mcmcglmm<-nnls.tree(cophenetic(tre_mcmcglmm),tre_mcmcglmm,
                                             rooted=TRUE,trace=0)
  else if(method=="extend"){
    h<-diag(vcv(tre_mcmcglmm))
    d<-max(h)-h
    ii<-sapply(1:Ntip(tre_mcmcglmm),function(x,y) which(y==x),
               y=tre_mcmcglmm$edge[,2])
    tre_mcmcglmm$edge.length[ii]<-tre_mcmcglmm$edge.length[ii]+d
  } else 
    cat("method not recognized: returning input tree\n\n")
  tre_mcmcglmm
}

tre_mcmcglmm<-force.ultrametric(tre_mcmcglmm,method="extend")
is.ultrametric(tre_mcmcglmm)

tre_mcmcglmm$edge.length[tre_mcmcglmm$edge.length < 0.0001] <- 0.0001
tre_mcmcglmm <- force.ultrametric(tre_mcmcglmm, "extend")


###run mcmcglmm just on habit without covariances ##########

prior1=list(R=list(V=diag(1)*1e-15, fix=1), G=list(G1=list(V=diag(1), nu=0.002, fix=1)))
habit <- MCMCglmm(habit~1, random=~animal, pedigree=tre_mcmcglmm, reduced=TRUE, data=data_mcmcglmm, prior=prior1, family="threshold", nitt=1000000, thin=1000, burnin=5000, pr=TRUE, pl=TRUE)
saveRDS(habit, file = "/home/suman/repo/Sec_wood_analyses/2024_Apr_11/thresholds_habit_Apr20_2024")

##Saved results
#RES_habit <- readRDS("/home/suman/repo/Sec_wood_analyses/Mar2020/compare_thresholds/predict_habit_may2020")
#RES_habit <- readRDS("/home/suman/repo/Sec_wood_analyses/2024_Apr_11/thresholds_habit_Apr20_2024")

RES_habit <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/predict_habit_may2020")

###get liabilities
#ntaxa <- nrow(data_mcmcglmm)
ntaxa <-  nrow(td_eudicots$dat)
RES_hab <- RES_habit$Liab[,1:ntaxa]
colnames(RES_hab) <- tre_mcmcglmm$tip.label
pred_habit <- apply(RES_hab, 2, function(x) sum(x>0)/length(x))
ave_liab <- apply(RES_hab, 2, function(x) median(x))

#dat_1 <- readRDS("/home/suman/repo/Sec_wood_analyses/Jul31_2022_figures/new_mydata") ## this is for ntaxa 4132 data set 

dat_1 <- data_mcmcglmm ## changed Apr 21, 2024
dat_1$ave_liab <- ave_liab
dat_1 <- mutate(dat_1, abs_ave_liab = abs(ave_liab))
dat_1 <- select(dat_1, animal, habit, ave_liab, abs_ave_liab)

###########################################################################################
#Lens_derived_woods <- readRDS("/home/suman/repo/Sec_wood_analyses/Nov20/sec_wood_iden/Lens_derived_woods")
Lens_derived_woods <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/Lens_derived_woods")

###########################################################################################

####################################################################################################################################
####################################################################################################################################
# FIGURE 1 Distribution of CorHMM fast and slow woody lineage and SIMMAP recon under A (MK-2states) and B (corHMM/hidden rates 4 states)
####################################################################################################################################
####################################################################################################################################

#### habit data
data_fig1 <- data.frame(td_eudicots[['woodiness']])
data_fig1 <- cbind(rownames(data_fig1), data_fig1) 
rownames(data_fig1) <- NULL
colnames(data_fig1) <- c("species", "habit")
data_fig1$habit <- factor(data_fig1$habit, levels=c("W", "H"))
data_fig1$animal <- factor(td_eudicots$phy$tip.label)


##get CorHMM slow/fast woody terminals
#corHMM_results <- readRDS("/home/suman/repo/Sec_wood_analyses/Mar2020/Scripts_for_manuscript_Jun4_2021/corHMM_result")
corHMM_results <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/corHMM_result")

corHMM_results <- data.frame(corHMM_results)
corHMM_results$animal <- rownames(corHMM_results)

#corHMM_results <- readRDS("/home/suman/repo/Sec_wood_analyses/Mar2020/Scripts_for_manuscript_Jun4_2021/corHMM_result")

#########################################################################################################
####### Figure1 (Simmap-MK)  
#####PROBABILITY OF SECONDARY WOODINESS IN % THE SIMMAP RECONSTRUCTIONS (CONTINUOUS)
#########################################################################################################
##get simmap reconstruction of primary woody vs secondary woody
#simmaps_2states <- readRDS("/home/suman/repo/Sec_wood_analyses/Nov20/withouthiddentraits/Dec3_2019_twostates_witout.RDS")

#Sec_wood_infer_1_70 <- readRDS("/home/suman/repo/Sec_wood_analyses/Nov20/withouthiddentraits/Sec_wood_infer_2states.RDS")
#Sec_wood_infer_71_100 <- readRDS("/home/suman/repo/Sec_wood_analyses/Nov20/withouthiddentraits/Sec_wood_infer_2states_71_100.RDS")

Sec_wood_infer_1_70 <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/Sec_wood_infer_2states.RDS")
Sec_wood_infer_71_100 <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/Sec_wood_infer_2states_71_100.RDS")


Sec_wood_infer <- left_join(Sec_wood_infer_1_70, Sec_wood_infer_71_100, by= 'Sec_wood_infer')

Sec_wood_infer$PrSecWood <- (rowSums(Sec_wood_infer== "FALSE"))/100
colnames(Sec_wood_infer)[which(names(Sec_wood_infer) == "Sec_wood_infer")] <- "animal"
Sec_wood_infer_woody <- select(Sec_wood_infer, animal, PrSecWood)

Sec_wood_infer_woody <- dplyr::inner_join(Sec_wood_infer_woody, data_fig1, by = "animal")
Sec_wood_infer_woody <- Sec_wood_infer_woody[Sec_wood_infer_woody$habit=="W",]
herb_infer_woody <- Sec_wood_infer_woody[Sec_wood_infer_woody$habit=="H",]

#Sec_wood_prob <- select(overlap_simmapSecW_threshold_ave_liab_mk, animal, habit.y,  PrSecWood )
Sec_wood_prob <- select(Sec_wood_infer_woody, animal, habit,  PrSecWood )

#Sec_wood_prob <- select(overlap_threshold_simmapSecW, animal, habit.y, estimated_threshold_state, PrSecWood )

CorHMM_Prob_sec_wood <- dplyr::inner_join(Sec_wood_prob, corHMM_results, by = "animal")

CorHMM_Prob_sec_wood$slow_fast <- ifelse(CorHMM_Prob_sec_wood$X2 > CorHMM_Prob_sec_wood$X4, "1", "2")

##prob of secondary woody
#CorHMM_Prob_sec_wood$woodtype <- ifelse(CorHMM_Prob_sec_wood$PrSecWood>0.70, "2", "1")

##prob of primary woody
CorHMM_Prob_sec_wood$woodtype <- ifelse(1-CorHMM_Prob_sec_wood$PrSecWood>0.70, "1", "2")

CorHMM_Prob_sec_wood_tree_dat <- make.treedata(tree, CorHMM_Prob_sec_wood) 


if (!require(viridis)) {
  install.packages("viridis")
  library(viridis)
}

#############################
####PLOTS####################
#############################
pdf("Fig1.pdf")
par(mar=c(0.05, 0.05, 0.05, 0.05), cex=0.85, cex.axis=0.85, cex.lab=0.85, cex.main=0.85)

# Creating the smaller main plot
plot(CorHMM_Prob_sec_wood_tree_dat$phy, type="fan", show.tip.label=FALSE)

##pro of primary woody
tiplabels(pch=22, bg=c("cyan2", "red")[CorHMM_Prob_sec_wood_tree_dat[[7]]], col=c("cyan2", "red")[CorHMM_Prob_sec_wood_tree_dat[[7]]], cex=3.0, font=1, offset=0.05)

normalized_PrSecWood <- round((CorHMM_Prob_sec_wood$PrSecWood - min(CorHMM_Prob_sec_wood$PrSecWood)) / (max(CorHMM_Prob_sec_wood$PrSecWood) - min(CorHMM_Prob_sec_wood$PrSecWood)) * 99)
color_palette <- viridis(100)  # Use viridis palette with 100 colors
tiplabels(pch=22, bg=color_palette[normalized_PrSecWood + 1], col= color_palette[normalized_PrSecWood + 1], cex=2.6, font=1, offset=5)

par(mar=c(10, 7, 10, 17))  # Adjust margins for the color bar c(bottom, left, top, right)
legend("topright", legend=c("CorHMM slow woody", "CorHMM fast woody"), pch=22, col=c("cyan2", "red"), pt.bg=c("cyan2", "red"), cex=0.8, bty="n")

# Create a continuous color bar for the legend
color_matrix <- matrix(seq_along(color_palette), ncol=1, nrow=length(color_palette))
layout(matrix(c(1, 2), nrow=1, ncol=2), widths=c(4, 1), heights=1)
image(1, seq(0, 1, length.out=length(color_palette)), t(color_matrix), col=color_palette, axes=FALSE, main="", xlab="", ylab="")
axis(4, las=1, at=seq(0, 1, length=5), labels=seq(0, 1, length=5))
title(main="Probability of secondary woodiness", side=4, line=3)
dev.off()
#############################################################################


#########################################################################################################
####### Figure S2 (Simmap-corHMM/hidden rate)  
#####PROBABILITY OF SECONDARY WOODINESS IN % THE SIMMAP RECONSTRUCTIONS (CONTINUOUS)
#########################################################################################################
##get simmap reconstruction of primary woody vs secondary woody
#Sec_wood_infer_1_50 <- readRDS("/home/suman/repo/Sec_wood_analyses/final_scripts_Jul2021/primarystateDetector_output/Sec_wood_infer_4states_1_50recons.RDS")
#Sec_wood_infer_51_100 <- readRDS( "/home/suman/repo/Sec_wood_analyses/final_scripts_Jul2021/primarystateDetector_output/Sec_wood_infer_4states_recoded_2_51_100recons.RDS")

Sec_wood_infer_1_50 <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/Sec_wood_infer_4states_1_50recons.RDS")
Sec_wood_infer_51_100 <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/Sec_wood_infer_4states_recoded_2_51_100recons.RDS")


Sec_wood_infer <- left_join(Sec_wood_infer_1_50, Sec_wood_infer_51_100, by= 'Sec_wood_infer')

Sec_wood_infer$PrSecWood <- (rowSums(Sec_wood_infer== "FALSE"))/100
colnames(Sec_wood_infer)[which(names(Sec_wood_infer) == "Sec_wood_infer")] <- "animal"
Sec_wood_infer_woody <- select(Sec_wood_infer, animal, PrSecWood)

Sec_wood_infer_woody <- dplyr::inner_join(Sec_wood_infer_woody, data_fig1, by = "animal")
Sec_wood_infer_woody <- Sec_wood_infer_woody[Sec_wood_infer_woody$habit=="W",]
herb_infer_woody <- Sec_wood_infer_woody[Sec_wood_infer_woody$habit=="H",]

#Sec_wood_prob <- select(overlap_simmapSecW_threshold_ave_liab_mk, animal, habit.y,  PrSecWood )
Sec_wood_prob <- select(Sec_wood_infer_woody, animal, habit,  PrSecWood )

#Sec_wood_prob <- select(overlap_threshold_simmapSecW, animal, habit.y, estimated_threshold_state, PrSecWood )

CorHMM_Prob_sec_wood <- dplyr::inner_join(Sec_wood_prob, corHMM_results, by = "animal")

CorHMM_Prob_sec_wood$slow_fast <- ifelse(CorHMM_Prob_sec_wood$X2 > CorHMM_Prob_sec_wood$X4, "1", "2")

##prob of secondary woody
#CorHMM_Prob_sec_wood$woodtype <- ifelse(CorHMM_Prob_sec_wood$PrSecWood>0.70, "2", "1")

##prob of primary woody
CorHMM_Prob_sec_wood$woodtype <- ifelse(1-CorHMM_Prob_sec_wood$PrSecWood>0.70, "1", "2")

CorHMM_Prob_sec_wood_tree_dat <- make.treedata(tree, CorHMM_Prob_sec_wood) 


#############################
####PLOTS####################
#############################
pdf("S2.pdf")
par(mar=c(0.05, 0.05, 0.05, 0.05), cex=0.85, cex.axis=0.85, cex.lab=0.85, cex.main=0.85)

# Creating the smaller main plot
plot(CorHMM_Prob_sec_wood_tree_dat$phy, type="fan", show.tip.label=FALSE)

##pro of primary woody
tiplabels(pch=22, bg=c("cyan2", "red")[CorHMM_Prob_sec_wood_tree_dat[[7]]], col=c("cyan2", "red")[CorHMM_Prob_sec_wood_tree_dat[[7]]], cex=3.0, font=1, offset=0.05)

library("viridis")
normalized_PrSecWood <- round((CorHMM_Prob_sec_wood$PrSecWood - min(CorHMM_Prob_sec_wood$PrSecWood)) / (max(CorHMM_Prob_sec_wood$PrSecWood) - min(CorHMM_Prob_sec_wood$PrSecWood)) * 99)
color_palette <- viridis(100)  # Use viridis palette with 100 colors
tiplabels(pch=22, bg=color_palette[normalized_PrSecWood + 1], col= color_palette[normalized_PrSecWood + 1], cex=2.6, font=1, offset=5)

par(mar=c(10, 7, 10, 17))  # Adjust margins for the color bar c(bottom, left, top, right)
legend("topright", legend=c("CorHMM slow woody", "CorHMM fast woody"), pch=22, col=c("cyan2", "red"), pt.bg=c("cyan2", "red"), cex=0.8, bty="n")

# Create a continuous color bar for the legend
color_matrix <- matrix(seq_along(color_palette), ncol=1, nrow=length(color_palette))
layout(matrix(c(1, 2), nrow=1, ncol=2), widths=c(4, 1), heights=1)
image(1, seq(0, 1, length.out=length(color_palette)), t(color_matrix), col=color_palette, axes=FALSE, main="", xlab="", ylab="")
axis(4, las=1, at=seq(0, 1, length=5), labels=seq(0, 1, length=5))
title(main="Probability of secondary woodiness", side=4, line=3)
dev.off()
#############################



###########################################################################################
############# Figure 2 scatter plots A (SIMMAP-MK PROBABLITY OF SECONDARY WOODINESS ~ THRESHOLD LIABILITY) ##################################
###########################################################################################

#simmaps_2states <- readRDS("/home/suman/repo/Sec_wood_analyses/Nov20/withouthiddentraits/Dec3_2019_twostates_witout.RDS")

#Sec_wood_infer_1_70 <- readRDS("/home/suman/repo/Sec_wood_analyses/Nov20/withouthiddentraits/Sec_wood_infer_2states.RDS")
#Sec_wood_infer_71_100 <- readRDS("/home/suman/repo/Sec_wood_analyses/Nov20/withouthiddentraits/Sec_wood_infer_2states_71_100.RDS")

Sec_wood_infer_1_70 <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/Sec_wood_infer_2states.RDS")
Sec_wood_infer_71_100 <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig1_2/Sec_wood_infer_2states_71_100.RDS")


Sec_wood_infer <- left_join(Sec_wood_infer_1_70, Sec_wood_infer_71_100, by= 'Sec_wood_infer')

Sec_wood_infer$PrSecWood <- (rowSums(Sec_wood_infer== "FALSE"))/100
colnames(Sec_wood_infer)[which(names(Sec_wood_infer) == "Sec_wood_infer")] <- "animal"
Sec_wood_infer_woody <- select(Sec_wood_infer, animal, PrSecWood)
Sec_wood_infer_woody <- dplyr::inner_join(Sec_wood_infer_woody, dat_1, by = "animal")
Sec_wood_infer_woody <- Sec_wood_infer_woody[Sec_wood_infer_woody$habit=="W",]
#herb_infer_woody <- Sec_wood_infer_woody[Sec_wood_infer_woody$habit=="H",]

#plot(hist(Sec_wood_infer_woody$PrSecWood))
#############Fig 2 A scatter plots A (MK-2states)
library(ggplot2)

# Assuming Sec_wood_infer_woody is your dataframe
plot <- ggplot(Sec_wood_infer_woody, aes(x=PrSecWood, y=abs_ave_liab)) +
  geom_point(shape=18, color="blue") +
  geom_smooth(method="lm", linetype="dashed", color="darkred", fill="blue") +
  annotate("text", x=0.8, y=2.5, label=paste("R = ", round(cor(Sec_wood_infer_woody$abs_ave_liab, Sec_wood_infer_woody$PrSecWood), 2)), size=5)

# Save the plot as a PDF in the specified directory
ggsave("Fig2A.pdf_abs_ave_liab.pdf", plot, device = "pdf", width = 10, height = 8, path = "/home/suman/repo/Sec_wood_analyses/2024_Apr_11")


# Assuming Sec_wood_infer_woody is your dataframe
plot <- ggplot(Sec_wood_infer_woody, aes(x=PrSecWood, y=ave_liab)) +
  geom_point(shape=18, color="blue") +
  geom_smooth(method="lm", linetype="dashed", color="darkred", fill="blue") +
  annotate("text", x=0.8, y=2.5, label=paste("R = ", round(cor(Sec_wood_infer_woody$ave_liab, Sec_wood_infer_woody$PrSecWood), 2)), size=5)

# Save the plot as a PDF in the specified directory
#############################
####PLOTS####################
#############################
ggsave("Figure2.pdf", plot, device = "pdf", width = 10, height = 8, path = "/home/suman/repo/Sec_wood_analyses/2024_Apr_11")
#############################

