
rm(list=ls())
library(phylolm)

library(geiger)
library(treeplyr)
library(phytools)
library(coda)
library(MCMCglmmRAM)
library(bayou)
#library(plyr)
library(ape)
#library(geiger)
library(dplyr)
library(taxonlookup)
library(doParallel)
library(corHMM)
#library(ratematrix)
library(rethinking)
library(phylopath)
library(data.table)

#install.packages("phylopath")
#remove.packages("phylopath")

tax <- taxonlookup::plant_lookup()

#_#Read tree
setwd("/home/suman/repo/Sec_wood_analyses/Jun17_2022")

#setwd("/home/suman/repo/Sec_wood_analyses/PPA_Nov6")
GBMBphylo<-read.newick("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/GBMB.tre")

detach("package:treeplyr", unload = TRUE) ## RUN THIS IF multi2di DOESEN'T WORK
tree <- multi2di(reorder(GBMBphylo, 'postorder'))
tree$edge.length[tree$edge.length==0] <- .Machine$double.eps

require(treeplyr)

#_# import growth form
growth_form<-read.table("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/GlobalWoodinessDatabase_Zanne_2014.txt",header=TRUE, sep=",", row.names=NULL)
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

td_eudicots <- filter(td_angiosperm, !(order %in%  non_eudicots_inc_Ceratophyllales))

td_eudicots <- filter(td_eudicots, !(woodiness == "variable"))
td_eudicots$dat$woodiness <- factor(td_eudicots$dat$woodiness, levels=c("W", "H"))
woodiness <- data.frame(td_eudicots[["woodiness"]])
woodiness <- cbind(rownames(woodiness), woodiness) 
rownames(woodiness) <- NULL
colnames(woodiness) <- c("species", "habit")

#_# get xylem/vessels conduit diamter data
conduit_diamter<-read.table("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/CombinedGFConduit.csv",header=TRUE, sep=",", row.names=NULL)
conduit_diamter$gs<-gsub(" ","_",conduit_diamter$gs)
conduit_diamter <- conduit_diamter[, c(1,3)]
colnames(conduit_diamter) <- c("species", "vesselSize")
conduit_data_wood <- make.treedata(td_eudicots$phy, conduit_diamter)
conduit_data_wood <- data.frame(conduit_data_wood[["vesselSize"]])
conduit_data_wood <- cbind(rownames(conduit_data_wood), conduit_data_wood) 
rownames(conduit_data_wood) <- NULL
colnames(conduit_data_wood) <- c("species", "vesselSize")

###import herb vessel data
conduit_diamter_herb<-read.table("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/herb_conduit_mapped.csv",header=TRUE, sep=",", row.names=NULL)
conduit_diamter_herb <- conduit_diamter_herb[,1:4]
conduit_diamter_herb$min_dia <- sapply(conduit_diamter_herb$min_dia, function(x){(pi*(x/1000)^2)/4})
conduit_diamter_herb$max_dia <- sapply(conduit_diamter_herb$max_dia, function(x){(pi*(x/1000)^2)/4})
conduit_diamter_herb$average_dia <- sapply(conduit_diamter_herb$average_dia, function(x){(pi*(x/1000)^2)/4})

conduit_diamter_herb_ave_dia <- select(conduit_diamter_herb, species, average_dia)
colnames(conduit_diamter_herb_ave_dia)[colnames(conduit_diamter_herb_ave_dia)=="average_dia"] <- "vesselSize"
head(conduit_data_wood) 
head(conduit_diamter_herb_ave_dia) 

conduit_data <- bind_rows(conduit_data_wood,conduit_diamter_herb_ave_dia)

#plot(density(conduit_data_wood$vesselSize), xlim = c(-0.01, 0.04), ylim = c(0,500), col="brown")
#lines(density(conduit_diamter_herb_ave_dia$vesselSize), col= "green")
#lines(density(conduit_data$vesselSize))
#woodiness <- data.table(woodiness, key = "species")
#conduit_data <- data.table(conduit_data, key = "species")

#_# make tree trait data involving coundit diameter and habit
woodiness <- data.table(woodiness)
conduit_data <- data.table(conduit_data)
conduit_data$vesselSize <- log(conduit_data$vesselSize)

woodiness_coundit_data <- full_join(woodiness, conduit_data, by = "species")  
td_woodiness_coundit <- make.treedata(td_eudicots$phy, woodiness_coundit_data)

#woodiness_coundit_data$animal <- factor(td_eudicots$phy$tip.label)

tree <- td_woodiness_coundit$phy
tree$node.label <- NULL

force.ultrametric<-function(tree,method=c("nnls","extend")){
  method<-method[1]
  if(method=="nnls") tree<-nnls.tree(cophenetic(tree),tree,
                                     rooted=TRUE,trace=0)
  else if(method=="extend"){
    h<-diag(vcv(tree))
    d<-max(h)-h
    ii<-sapply(1:Ntip(tree),function(x,y) which(y==x),
               y=tree$edge[,2])
    tree$edge.length[ii]<-tree$edge.length[ii]+d
  } else 
    cat("method not recognized: returning input tree\n\n")
  tree
}

tree<-force.ultrametric(tree,method="extend")
is.ultrametric(tree)

tree$edge.length[tree$edge.length < 0.0001] <- 0.0001
tree <- force.ultrametric(tree, "extend")


#_# import species height data
raw_ht = fread("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/6799.txt", header = T, sep = "\t", dec = ".",data.table = T)
setkey(raw_ht,TraitName)
filtered_data <- raw_ht["Plant height vegetative"]
filtered_data <- filtered_data[,c("SpeciesName", "AccSpeciesName", "OrigValueStr", "OrigUnitStr" )]

vf <- filtered_data[grepl("^\\.*\\d+\\.*\\d*$", filtered_data$OrigValueStr),]
unique(vf$OrigUnitStr)

cms <- filter(vf, OrigUnitStr == "cm")
cms$OrigValueStr<- as.numeric(cms$OrigValueStr)
cms <- filter(cms, OrigValueStr > 0)
cms$OrigValueStr <- sapply(cms$OrigValueStr, function(x){x/100})
cms$OrigUnitStr[cms$OrigUnitStr=="cm"] <- "m"


ms <- filter(vf, OrigUnitStr == "m")
ms$OrigValueStr<- as.numeric(ms$OrigValueStr)
ms <- filter(ms, OrigValueStr > 0)

mm <- filter(vf, OrigUnitStr == "mm")
mm$OrigValueStr<- as.numeric(mm$OrigValueStr)
mm <- filter(mm, OrigValueStr > 0)
mm$OrigValueStr <- sapply(mm$OrigValueStr, function(x){x/1000})
mm$OrigUnitStr[mm$OrigUnitStr=="mm"] <- "m"


ft <- filter(vf, OrigUnitStr == "feet")
ft$OrigValueStr<- as.numeric(ft$OrigValueStr)
ft <- filter(ft, OrigValueStr > 0)
ft$OrigValueStr <- sapply(ft$OrigValueStr, function(x){x*0.3048})
ft$OrigUnitStr[ft$OrigUnitStr=="feet"] <- "m"

max(cms$OrigValueStr)
max(ms$OrigValueStr)
max(mm$OrigValueStr)
max(ft$OrigValueStr)

full_sp_height <- bind_rows(cms, ms, mm, ft)
full_sp_height <- distinct(full_sp_height)

full_sp_height$AccSpeciesName <- gsub(" ","_",full_sp_height$AccSpeciesName)
full_sp_height$AccSpeciesName <- sub("_subsp\\..+", "",full_sp_height$AccSpeciesName)
full_sp_height$AccSpeciesName <- sub("_var\\..+", "",full_sp_height$AccSpeciesName)
full_sp_height$AccSpeciesName <- sub("_ssp\\..+", "",full_sp_height$AccSpeciesName)

full_sp_height$SpeciesName <- NULL
full_sp_height <- distinct(full_sp_height)
full_sp_height <- filter(full_sp_height, !AccSpeciesName == "Unidentified_species")

full_sp_height <- data.frame(full_sp_height)


full_sp_height <- full_sp_height %>% 
  group_by(AccSpeciesName) %>%
  filter(OrigValueStr==max(OrigValueStr))


#_# get phenology data
phenology_data <- read.table("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/speciesTraitDataAEZ3.csv", header= TRUE,sep=",", row.names=NULL)
phenology_data$gs <- gsub(" ","_",phenology_data$gs)
phenology_data <- select(phenology_data, gs, phenology)
phenology_data <- filter(phenology_data, phenology!="D_EV")
colnames(phenology_data) <- c("species", "phenology")


#_# get climate data (temp and precip)
climate_data<-read.table("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/species_summaries_all.csv",header=TRUE, sep=",", row.names=NULL)
names(climate_data)[1] <- "species"
climate_data$species <- gsub(" ","_",climate_data$species)
climate_data$temperature <- sapply(climate_data$tmin.025, function(x){log((x/10.)+273.15)})
temperature <- dplyr::select(climate_data, species, temperature)
temperature <- temperature[!is.na(temperature$temperature),]
#pmin.025 <- dplyr::select(climate_data, species, pmin.025)
pmin.99 <- dplyr::select(climate_data, species, pmin.99)
pmin.99 <- pmin.99[!is.na(pmin.99$pmin.99),]
#_# gather climate data and height data
tmp_data <- make.treedata(td_eudicots$phy, temperature)
ht_data <- make.treedata(td_eudicots$phy, full_sp_height)
#vd_data <- make.treedata(td_eudicots$phy, conduit_diamter)
#pmin_data <- make.treedata(td_eudicots$phy, pmin.025)
pmin_data <- make.treedata(td_eudicots$phy, pmin.99)

TM <- data.frame(tmp_data[["temperature"]])
HT <- data.frame(ht_data[["OrigValueStr"]])
#VS <- data.frame(vd_data[["vesselSize"]])
#PP <- data.frame(pmin_data[["pmin.025"]])
PP <- data.frame(pmin_data[["pmin.99"]])

#TM %>% dplyr::drop_na()

colnames(TM) <- "logLowTmp"
colnames(HT) <- "log_SL"
#colnames(VS) <- "log_VD"
colnames(PP) <- "log_PP"


TM <- cbind(rownames(TM), TM) ##8 NA
rownames(TM) <- NULL
colnames(TM) <- c("species", "logLowTmp")

HT <- cbind(rownames(HT), HT) ## no NA
rownames(HT) <- NULL
colnames(HT) <- c("species", "log_SL")
HT$log_SL <- sapply(HT$log_SL, function(x){log(x)}) 


#VS <- cbind(rownames(VS), VS) ## no NA
#rownames(VS) <- NULL
#colnames(VS) <- c("species", "log_VD")
#VS$log_VD <- sapply(VS$log_VD, function(x){log(x)}) 

PP <- cbind(rownames(PP), PP) ## 8 NA
rownames(PP) <- NULL
colnames(PP) <- c("species", "log_PP")
PP$log_PP <- sapply(PP$log_PP, function(x) ifelse(x == 0, 0.1, x))
PP$log_PP <- sapply(PP$log_PP, function(x){log(x)}) 



#_# combine conduit-habit data with TM, HT and PP
woodiness_coundit_data_Temp <- full_join(woodiness_coundit_data, TM, by = "species")  

woodiness_coundit_data_temp_ht <- full_join(woodiness_coundit_data_Temp, HT, by = "species")  
woodiness_coundit_data_temp_ht_pp <- full_join(woodiness_coundit_data_temp_ht, PP, by = "species") 
woodiness_coundit_data_temp_ht_pp_phenology <- full_join(woodiness_coundit_data_temp_ht_pp, phenology_data, by = "species")



#reduced_woodiness_coundit_data_temp_ht_pp <- woodiness_coundit_data_temp_ht_pp[!with(woodiness_coundit_data_temp_ht_pp,is.na(woodiness_coundit_data_temp_ht_pp$logLowTmp)& is.na(woodiness_coundit_data_temp_ht_pp$vesselSize)),]

woodiness_coundit_data_temp_ht_pp_phenology1 <- make.treedata(ht_data$phy, woodiness_coundit_data_temp_ht_pp_phenology)
reduced_data <- data.frame(woodiness_coundit_data_temp_ht_pp_phenology1$dat)
row.names(reduced_data) <- woodiness_coundit_data_temp_ht_pp_phenology1$phy$tip.label
reduced_data$animal <- factor(woodiness_coundit_data_temp_ht_pp_phenology1$phy$tip.label)

#woodiness_coundit_data_temp_ht_pp$animal <-  factor(tree$tip.label)
tree_red <- woodiness_coundit_data_temp_ht_pp_phenology1$phy
tree_red$node.label <- NULL
tree_red<-force.ultrametric(tree_red,method="extend")
is.ultrametric(tree_red)

tree_red$edge.length[tree_red$edge.length < 0.0001] <- 0.0001
tree_red <- force.ultrametric(tree_red, "extend")



summary(reduced_data)
#names(reduced_data)[names(reduced_data) == 'vesselSize'] <- 'log_VD'


#prior3=list(R=list(V=diag(3)*1e-15, fix=1), G=list(G1=list(V=diag(3), nu=0.002, fix=3)))  # With reduced models the residual covariance matrix should be fixed at zero.
#VD_SL_habit_reduced_withherb<-MCMCglmm(cbind(vesselSize,log_SL,habit)~trait-1, nitt =100000,thin = 50, burnin=10000, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree_red, data=reduced_data, prior=prior3, pr=TRUE, pl=TRUE, family=c("gaussian", "gaussian", "threshold"))

#saveRDS(VD_SL_habit_reduced_withherb, file = "VD_SL_habit_reduced_withherb_Nov6")

#prior2=list(R=list(V=diag(2)*1e-15, fix=1), G=list(G1=list(V=diag(2), nu=0.002, fix=2)))  # With reduced models the residual covariance matrix should be fixed at zero.
#VD_habit_reduced<-MCMCglmm(cbind(vesselSize,habit)~trait-1, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree_red, reduced=TRUE, data=reduced_data, prior=prior2, pr=TRUE, pl=TRUE, family=c("gaussian", "threshold"),  nitt =100000,thin = 50, burnin=10000)
#saveRDS(VD_habit_reduced, file ='VD_habit_reduced_Nov6')

#prior2=list(R=list(V=diag(2)*1e-15, fix=1), G=list(G1=list(V=diag(2), nu=0.002, fix=2)))  # With reduced models the residual covariance matrix should be fixed at zero.
#SL_habit_reduced<-MCMCglmm(cbind(log_SL,habit)~trait-1, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree_red, reduced=TRUE, data=reduced_data, prior=prior2, pr=TRUE, pl=TRUE, family=c("gaussian", "threshold"),  nitt =100000,thin = 50, burnin=10000)
#saveRDS(SL_habit_reduced, file ='SL_habit_reduced_Nov6')


#prior1=list(R=list(V=diag(1)*1e-15, fix=1), G=list(G1=list(V=diag(1), nu=0.002, fix=1)))
#habit_reduced <- MCMCglmm(habit~1, random=~animal, pedigree=tree_red, reduced=TRUE,  data=reduced_data, prior=prior1, family="threshold", nitt =100000,thin =50, burnin=10000, pr=TRUE, pl=TRUE)
#saveRDS(habit_reduced, file ='habit_reduced_Nov12')

#species_list <- woodiness_coundit_data_temp_ht_pp$animal
#species_list <- as.character(species_list)

#colnames(imputed_VD_liabilites) <- species_list

#fitglm <- glm(habit ~log_PP, data=reduced_data, family="binomial")


###################################
###################################
# Figure 5 and and supplementary S4.2 

# tmp, pheno,SL, phe-tmp, VD - 5 parameters
###################################
###################################

#models_5 <- source("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/model_5by5b.R") ## all possible connections
models_5 <- source("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/Nov4_5model.R")




mydata <- reduced_data

names(mydata)[names(mydata) == "vesselSize"] <- "log_VD"

mydata$phenology <- ifelse(mydata$phenology == "EV", 1, 0) 
mydata <- mutate(mydata, phe_tmp = (logLowTmp-5.59)* (phenology-0.7198466))
rownames(mydata) <- mydata$animal
mydata$phenology <- as.factor(mydata$phenology)

mydata$phenology <- as.factor(mydata$phenology)
result2 <- phylo_path(models_5$value, data = mydata, tree = tree_red, model = 'BM')
s <- summary(result2)
plot(s[1:10,])

best<- best(result2)
average <- average(result2)

#############################
####PLOTS####################
#############################

pdf("Figure5A.pdf")
plot(best)
dev.off()

pdf("Figure5B.pdf")
plot(average)
dev.off()


pdf("S4.2 .pdf")
plot_model_set(c(models_5$value[310], models_5$value[326], models_5$value[53], models_5$value[302], models_5$value[61]))
dev.off()
#############################
#############################


# best_model <- best(result2)
# plot(best_model, curvature = 0.1)

# average_model <- average(result2)
# plot(average_model, curvature = 0.1,  algorithm = 'mds')
# plot(average_model, curvature = 0.1)
# 
# average_model_full <- average(result2, avg_method = "full")
# plot(average_model, algorithm = 'sugiyama', curvature = 0.2, text_size = 0.0, labels = c(logLowTmp = "Min. Temperature", log_VD ="VD", phe_tmp = "pheXtmp", phenology = "phenology", log_SL = "Height"  ) )
# plot(average_model, algorithm = 'mds', curvature = 0.1, labels = c(logLowTmp = "Min. Temperature", log_VD ="VD", phe_tmp = "phe X tmp", phenology = "Phenology", log_SL = "Height"  ) )
# 
# 
# pairs(dplyr::select(result2$data,  log_SL, log_VD, logLowTmp))
# 
# ###previous all links possible models
# result3 <- readRDS("/home/suman/repo/Sec_wood_analyses/PPA_Nov6/result5_3338models")
# best_model <- best(result3)
# plot(best_model, curvature = 0.1)
# ###only Woody taxa
# 
# 
# alternate_models2 <- define_model_set(
# model309  = c(log_VD ~ log_SL, log_VD ~ phenology, log_SL ~ phenology, phe_tmp ~ phenology, log_SL ~ phe_tmp, log_VD ~ logLowTmp, log_SL ~ logLowTmp, phenology ~ logLowTmp),
# model325  = c(log_VD ~ log_SL, log_VD ~ phenology, log_SL ~ phenology, log_SL ~ phe_tmp, log_VD ~ logLowTmp, log_SL ~ logLowTmp, phenology ~ logLowTmp),
# model60  = c(log_SL ~ log_VD, log_VD ~ phenology, log_SL ~ phenology, phe_tmp ~ phenology, log_SL ~ phe_tmp, log_VD ~ logLowTmp, log_SL ~ logLowTmp, phenology ~ logLowTmp),
# model75  = c(log_SL ~ log_VD, log_VD ~ phenology, log_SL ~ phenology, log_VD ~ phe_tmp, phenology ~ logLowTmp))
# plot_model_set(alternate_models2)
# 
# 
# result <- phylo_path(alternate_models2, data = mydata, tree = tree_red, model = 'BM')
# s <- summary(result)
# plot(s)
# best_model <- best(result)
# plot(best_model, curvature = 0.1)
# average_model <- average(result)
# plot(average_model, curvature = 0.1)
# 


# tmp, pheno,SL, phe-tmp, VD - 5 models END
###################################

# models_5 <- source("Nov4_5model.R")
# models_4_VD <- source("models_SLLiabVDTmp.R")
# models_4_impVD <- source("models_SLLiabImpVD.R")
# plot_model_set(c(models_4$value[8], models_4$value[28], models_4$value[7],models_4$value[2], models_4$value[93], models_4$value[7], models_4$value[107], models_4$value[22]))

###################################
###################################
# Supplementary S4.3 - A
###################################
###################################
#####Only_habit_reduced ###########
### 4 variables

#First get the liabilities
#prior1=list(R=list(V=diag(1)*1e-15, fix=1), G=list(G1=list(V=diag(1), nu=0.002, fix=1)))
#habit_reduced <- MCMCglmm(habit~1, random=~animal, pedigree=tree_red, reduced=TRUE,  data=reduced_data, prior=prior1, family="threshold", nitt =100000,thin =50, burnin=10000, pr=TRUE, pl=TRUE)
#saveRDS(habit_reduced, file ='habit_reduced_Nov12')

habit_reduced <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/habit_reduced_Nov12") ## only habit NO covariance structure
imputed_liabilites_habit <- data.frame(habit_reduced$Liab)

#bestones <- c(models_4_habit_VD_Tmp_SL$value[23], models_4_habit_VD_Tmp_SL$value[3], models_4_habit_VD_Tmp_SL$value[21], models_4_habit_VD_Tmp_SL$value[86], models_4_habit_VD_Tmp_SL$value[42], models_4_habit_VD_Tmp_SL$value[22])
#plot_model_set(bestones)

## all possible models
models_4_habit_VD_Tmp_SL <- source("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/models_SLhabitVDTmp.R")
#plot_model_set(models_4_habit_VD_Tmp_SL$value[11:22])

library(data.table)

sampleImputedFn2 <- function(x){  
  
  #imputed_VD_liabilities4 <-  sample_n(imputed_liabilites_habit,1)
  imputed_VD_liabilities4 <-  imputed_liabilites_habit[x,]
  #track <- apply(imputed_VD_liabilities4,1,mean)
  #track <- imputed_VD_liabilities4[1,1]
  
  
  mydata <- reduced_data
  mydata$phenology <- ifelse(mydata$phenology == "EV", 1, 0) 
  mydata <- mutate(mydata, phe_tmp = (logLowTmp-5.59)* (phenology-0.7198466))
  rownames(mydata) <- mydata$animal
  
  liabilities1 <- imputed_VD_liabilities4[,1:4132]
  colnames(liabilities1) <- mydata$animal
  liabilities1 <- t(liabilities1)
  
  colnames(liabilities1) <- "liabilities"
  liabilities1 <- data.frame(liabilities1)
  setDT(liabilities1, keep.rownames = TRUE)[]
  colnames(liabilities1) <- c("animal", "liability")
  
  
  mydata <- merge(mydata, liabilities1, by = "animal")
  rownames(mydata) <- mydata$animal
  
  colnames(mydata)[which(names(mydata) == "habit")] <- "real_habit"
  colnames(mydata)[which(names(mydata) == "liability")] <- "habit"
  colnames(mydata)[which(names(mydata) == "vesselSize")] <- "log_VD"
  
  result <- phylo_path(models_4_habit_VD_Tmp_SL$value, data = mydata, tree = tree_red, model = 'BM')
  #result <- phylo_path(alternate_models2_imputed, data = mydata, tree = tree_red, model = 'BM')
  
  s <- summary(result)
  #plot(s)
  
  
  
  best_model <- best(result)
  average_model <- average(result)
  #plot(average_model)
  #plot(best_model)
  #return(best_model)
  #print(x)
  #print(track)
  #return(best_model)
  return(average_model)
  
}


ord <- c("logLowTmp", "habit", "log_SL", "log_VD")


coefs_habit_reduced_4para_Jun21_2022 <- lapply(1:1800, function(x) sampleImputedFn2(x)$coef[ord,ord])
#saveRDS(coefs_habit_reduced_4para_Jun21_2022, file ='coefs_habit_reduced_4para_Jun21_2022_best_model')
saveRDS(coefs_habit_reduced_4para_Jun21_2022, file ='coefs_habit_reduced_4para_Jun22_2022_average_model')


coefs2 <- readRDS('/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/coefs_habit_reduced_4para_Jun21_2022_best_model')
coefs2 <- readRDS('/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/coefs_habit_reduced_4para_Jun22_2022_average_model')



tmp4 <- matrix(0, ncol=4, nrow=4)
for(i in 1:length(coefs2)){
  tmp4 <- tmp4 + coefs2[[i]]
}

tmp4 <- tmp4/1800

#plot(best_model)
DAG_habit<- best_model
DAG_habit <- average_model

DAG_habit$coef <- tmp4

#############################
####PLOTS####################
#############################
pdf("S4.3-A.pdf")
plot(DAG_habit, curvature = 0.1)
dev.off()
#############################


####################################################################################################################################
###################################
###################################
# Supplementary S4.3 - B
###################################
###################################
#####Only_habit_reduced ######### ### 5 variables
####################################################################################################################################
#JUN21 2022
### 5 variables
#models_5a <- source("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/Nov_6_6.R")

models_5b <- source("/home/suman/repo/Sec_wood_analyses/Mar2020/model_5by5c_habit.R") # fully ex
#plot_model_set(c(models_5b$value[110], models_5b$value[200], models_5b$value[161], models_5b$value[899]))


habit_reduced <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/habit_reduced_Nov12") ## only habit NO covariance structure
imputed_liabilites_habit <- data.frame(habit_reduced$Liab)

imputed_liabilites_habit_100sampled <- imputed_liabilites_habit[sample(nrow(imputed_liabilites_habit), 100), ]


sampleImputedFn2 <- function(x){  
  
  #imputed_VD_liabilities4 <-  sample_n(imputed_liabilites_habit,1)
  #imputed_VD_liabilities4 <-  imputed_liabilites_habit_100sampled[x,]
  imputed_VD_liabilities4 <-  imputed_liabilites_habit[x,]
  
  mydata <- reduced_data
  mydata$phenology <- ifelse(mydata$phenology == "EV", 1, 0) 
  mydata <- mutate(mydata, phe_tmp = (logLowTmp-5.59)* (phenology-0.7198466))
  rownames(mydata) <- mydata$animal
  
  liabilities1 <- imputed_VD_liabilities4[,1:4132]
  colnames(liabilities1) <- mydata$animal
  liabilities1 <- t(liabilities1)
  
  colnames(liabilities1) <- "liabilities"
  liabilities1 <- data.frame(liabilities1)
  setDT(liabilities1, keep.rownames = TRUE)[]
  colnames(liabilities1) <- c("animal", "liability")
  
  
  mydata <- merge(mydata, liabilities1, by = "animal")
  rownames(mydata) <- mydata$animal
  
  #colnames(mydata)[which(names(mydata) == "phenology")] <- "real_phenology"
  #colnames(mydata)[which(names(mydata) == "phe_tmp")] <- "phenology"
  
  #colnames(mydata)[which(names(mydata) == "habit")] <- "real_habit"
  #colnames(mydata)[which(names(mydata) == "liability")] <- "habit"
  result <- phylo_path(models_5b$value, data = mydata, tree = tree_red, model = 'BM')
  #result <- phylo_path(alternate_models2_imputed, data = mydata, tree = tree_red, model = 'BM')
  
  s <- summary(result)
  #plot(s)
  
  
  
  best_model <- best(result)
  average_model <- average(result)
  #plot(average_model)
  #plot(best_model)
  #return(best_model)
  track <- imputed_VD_liabilities4[1,1]
  print(x)
  print(track)
  return(average_model)
  
}


ord <- c("logLowTmp",  "log_VD","habit", "log_SL",  "phenology")
#ord <- c("logLowTmp", "habit", "log_SL", "log_VD")

coefs_habit_reduced_5para_all_sampled_Jun25_2022 <- lapply(1:1800, function(x) sampleImputedFn2(x)$coef[ord,ord])
saveRDS(coefs_habit_reduced_5para_all_sampled_Jun25_2022, file ='coefs_habit_reduced_5para_phen_habitBinary_allsampled_Jun25_2022_average_models')


#coefs_habit_reduced_5para_all_sampled_Jun23_2022 <- lapply(1:1800, function(x) sampleImputedFn2(x)$coef[ord,ord])
#saveRDS(coefs_habit_reduced_5para_all_sampled_Jun23_2022, file ='coefs_habit_reduced_5para_tmpxphen_allsampled_Jun23_2022_average_models')


coefs2 <- readRDS('/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/coefs_habit_reduced_5para_phen_allsampled_Jun25_2022_average_models')

coefs2 <- readRDS('/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig_5_S4.2_S4.3/coefs_habit_reduced_5para_tmpxphen_allsampled_Jun24_2022_average_models')

#coefs2<- coefs_habit_reduced_5para_all_sampled_Jun25_2022

tmp4 <- matrix(0, ncol=5, nrow=5)
for(i in 1:length(coefs2)){
  tmp4 <- tmp4 + coefs2[[i]]
}

tmp4 <- tmp4/1800

#plot(best_model)
DAG_habit<- best_model
DAG_habit <- average_model

DAG_habit$coef <- tmp4

#############################
####PLOTS####################
#############################
pdf("S4.3-B.pdf")
plot(DAG_habit, curvature = 0.1)
dev.off()
#############################

#