rm(list=ls())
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
library(ggplot2)
#install.packages("ggpubr")
library(ggpubr)
library(data.table)
tax <- taxonlookup::plant_lookup()



##################################################################################################################
#getting the data file
##################################################################################################################
tax <- taxonlookup::plant_lookup()

#_#Read tree
#setwd("/home/suman/repo/Sec_wood_analyses/July25")
GBMBphylo<-read.newick("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig3/GBMB.tre")

detach("package:treeplyr", unload = TRUE) ## RUN THIS IF multi2di DOESEN'T WORK

tree <- multi2di(reorder(GBMBphylo, 'postorder'))
tree$edge.length[tree$edge.length==0] <- .Machine$double.eps

#_# import growth form
growth_form<-read.table("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig3/GlobalWoodinessDatabase_Zanne_2014.txt",header=TRUE, sep=",", row.names=NULL)
growth_form$gs<-gsub(" ","_",growth_form$gs)
growth_form <- growth_form[, c(1, 2)]

#_# make tree-trait (habit) data with only eudicots
library(treeplyr)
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


#td_eudicots <- filter(td_eudicots, !(woodiness == "variable"))

td_angiosperm <- filter(td_angiosperm, !(woodiness == "variable"))
#td_eudicots$dat$woodiness <- factor(td_eudicots$dat$woodiness, levels=c("W", "H"))

td_angiosperm$dat$woodiness <- factor(td_angiosperm$dat$woodiness, levels=c("W", "H"))


#woodiness <- data.frame(td_eudicots[["woodiness"]])

woodiness <- data.frame(td_angiosperm[["woodiness"]])


woodiness <- cbind(rownames(woodiness), woodiness) 
rownames(woodiness) <- NULL
colnames(woodiness) <- c("species", "habit")

#_# get xylem/vessels conduit diamter data
conduit_diamter<-read.table("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig3/CombinedGFConduit.csv",header=TRUE, sep=",", row.names=NULL)
conduit_diamter$gs<-gsub(" ","_",conduit_diamter$gs)
conduit_diamter <- conduit_diamter[, c(1,3)]
colnames(conduit_diamter) <- c("species", "vesselSize")

#conduit_data_wood <- make.treedata(td_eudicots$phy, conduit_diamter)

conduit_data_wood <- make.treedata(td_angiosperm$phy, conduit_diamter)

conduit_data_wood <- data.frame(conduit_data_wood[["vesselSize"]])
conduit_data_wood <- cbind(rownames(conduit_data_wood), conduit_data_wood) 
rownames(conduit_data_wood) <- NULL
colnames(conduit_data_wood) <- c("species", "vesselSize")

###import herb vessel data
conduit_diamter_herb<-read.table("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig3/herb_conduit_mapped.csv",header=TRUE, sep=",", row.names=NULL)
conduit_diamter_herb <- conduit_diamter_herb[,1:4]
conduit_diamter_herb$min_dia <- sapply(conduit_diamter_herb$min_dia, function(x){(pi*(x/1000)^2)/4})
conduit_diamter_herb$max_dia <- sapply(conduit_diamter_herb$max_dia, function(x){(pi*(x/1000)^2)/4})
conduit_diamter_herb$average_dia <- sapply(conduit_diamter_herb$average_dia, function(x){(pi*(x/1000)^2)/4})
# 
conduit_diamter_herb_ave_dia <- select(conduit_diamter_herb, species, average_dia)
colnames(conduit_diamter_herb_ave_dia)[colnames(conduit_diamter_herb_ave_dia)=="average_dia"] <- "vesselSize"
head(conduit_data_wood) 
head(conduit_diamter_herb_ave_dia) 
# 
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

#td_woodiness_coundit <- make.treedata(td_eudicots$phy, woodiness_coundit_data)
td_woodiness_coundit <- make.treedata(td_angiosperm$phy, woodiness_coundit_data)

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
raw_ht = fread("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig3/6799.txt", header = T, sep = "\t", dec = ".",data.table = T)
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

####
#_# get phenology data
phenology_data <- read.table("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig3/speciesTraitDataAEZ3.csv", header= TRUE,sep=",", row.names=NULL)
phenology_data$gs <- gsub(" ","_",phenology_data$gs)
phenology_data <- select(phenology_data, gs, phenology)
phenology_data <- filter(phenology_data, phenology!="D_EV")
colnames(phenology_data) <- c("species", "phenology")

#_# get climate data (temp and precip)
climate_data<-read.table("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig3/species_summaries_all.csv",header=TRUE, sep=",", row.names=NULL)
names(climate_data)[1] <- "species"
climate_data$species <- gsub(" ","_",climate_data$species)
climate_data$temperature <- sapply(climate_data$tmin.025, function(x){log((x/10.)+273.15)})
#climate_data$temperature <- sapply(climate_data$tmin.05, function(x){log((x/10.)+273.15)})
#climate_data$temperature <- sapply(climate_data$tmin.99, function(x){log((x/10.)+273.15)})

temperature <- dplyr::select(climate_data, species, temperature)
temperature <- temperature[!is.na(temperature$temperature),]
pmin.025 <- dplyr::select(climate_data, species, pmin.025)
pmin.025 <- pmin.025[!is.na(pmin.025$pmin.025),]

#pmin.025 <- pmin.025[pmin.025$pmin.025>0,] #Suman added
#pmin.025 <- pmin.025[!pmin.025$pmin.025 < 6,] #Suman added

#pmin.99 <- dplyr::select(climate_data, species, pmin.90)

#pmin.99 <- dplyr::select(climate_data, species, pmin.99)
#pmin.99 <- pmin.99[!is.na(pmin.99$pmin.99),]

#_# gather climate data and height data

#tmp_data <- make.treedata(td_eudicots$phy, temperature)
#ht_data <- make.treedata(td_eudicots$phy, full_sp_height)

tmp_data <- make.treedata(td_angiosperm$phy, temperature)
ht_data <- make.treedata(td_angiosperm$phy, full_sp_height)

#vd_data <- make.treedata(td_eudicots$phy, conduit_diamter)
pmin_data <- make.treedata(td_angiosperm$phy, pmin.025)
#pmin_data <- make.treedata(td_eudicots$phy, pmin.99)
#pmin_data <- make.treedata(td_angiosperm$phy, pmin.99)

TM <- data.frame(tmp_data[["temperature"]])
HT <- data.frame(ht_data[["OrigValueStr"]])
#VS <- data.frame(vd_data[["vesselSize"]])
PP <- data.frame(pmin_data[["pmin.025"]])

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
PP$log_PP <- sapply(PP$log_PP, function(x) ifelse(x == 0, 0.001, x))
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


#pairs(dplyr::select(reduced_data,  log_SL, logLowTmp, vesselSize))

#summary(reduced_data)
names(reduced_data)[names(reduced_data) == 'vesselSize'] <- 'log_VD'

#saveRDS(reduced_data, "/home/suman/repo/Sec_wood_analyses/Mar2020/plant_trait_data")

mydata <-reduced_data
summary(mydata)
head(mydata)
mydata$phenology <- ifelse(mydata$phenology == "EV", 1, 0) 

#subset <- na.omit(mydata[3])
#subset_mydata_tree <- make.treedata(tree_red, subset)
#subset_mydata <- data.frame(subset_mydata_tree$dat)
#row.names(subset_mydata) <- subset_mydata_tree$phy$tip.label
#fit <- phylolm(logLowTmp~1, phy=subset_mydata_tree$phy, data = subset_mydata, model = 'BM')
#fit


#subset2 <- na.omit(mydata[6])
#subset_mydata_tree2 <- make.treedata(tree_red, subset2)
#subset_mydata2 <- data.frame(subset_mydata_tree2$dat)
#row.names(subset_mydata2) <- subset_mydata_tree2$phy$tip.label
#fit2 <- phylolm(phenology~1, phy=subset_mydata_tree2$phy, data = subset_mydata2, model = 'BM')
#fit2
#summary(fit)

new_mydata <- mutate(mydata, phe_tmp = (logLowTmp-5.59)* (phenology-0.7198466))
#new_mydata <- mutate(mydata, phe_tmp = (logLowTmp)* (phenology))
new_mydata$phenology<- as.factor(new_mydata$phenology)

new_mydata$habit <- ifelse(new_mydata$habit == "W", 1, 0) 
new_mydata$habit<- as.factor(new_mydata$habit)


is.factor(new_mydata$phenology)
is.factor(new_mydata$habit)

rownames(new_mydata) <- new_mydata$animal
#saveRDS(new_mydata, file= "/home/suman/repo/Sec_wood_analyses/Jul31_2022_figures/new_mydata")


####################################################################################################################################
####################################################################################################################################
# fig 3 Testing correlations among different variables affecting plant growth habits, height, and conduit size
############ ########################################################################################################################
####################################################################################################################################

#new_mydata_twoPPtypes <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig3/new_mydata_twoPPtypes.RDS")
#threshold_data <- new_mydata_twoPPtypes

threshold_data <- new_mydata
rownames(threshold_data) <- NULL
tree <- tree_red
library(Matrix)

threshold_data <- data.frame(threshold_data)


#prior6=list(R=list(V=diag(6)*1e-13, fix=1), G=list(G1=list(V=diag(6), nu=0.002)))  # this was the original - With reduced models the residual covariance matrix should be fixed at zero.

#mglmm_full<-MCMCglmm(cbind(log_SL, log_VD, logLowTmp, phe_tmp, phenology, habit)~trait-1, nitt =100000,thin = 100, burnin=10000, random=~us(trait):animal, rcov=~us(trait):units, pedigree=tree, reduced=TRUE, data=threshold_data, prior=prior6, pr=TRUE, pl=TRUE, family=c("gaussian","gaussian", "gaussian","gaussian", "threshold", "threshold"))

saveRDS(mglmm_full, file = "/home/suman/repo/Sec_wood_analyses/2024_Apr_11/VD_SL_phe_logLowTmp_habit_Apr_2024")

#saveRDS(VD_SL_phe_logLowTmp_habit_Jun30_2022, file = "/home/suman/repo/Sec_wood_analyses/Jun17_2022/VD_SL_phe_logLowTmp_habit_Jun30_2022")

#mglmm_full <- readRDS("/home/suman/repo/Sec_wood_analyses/Mar2020/Scripts_for_manuscript_Jun4_2021/result_threshold_model_analysis_Section1/VD_SL_phe_logLowTmp_habit")

mglmm_full <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig3/VD_SL_phe_logLowTmp_habit")


VD_SL <- mglmm_full$VCV[,2]/sqrt(mglmm_full$VCV[,1]*mglmm_full$VCV[,8])
SL_tmp <- mglmm_full$VCV[,3]/sqrt(mglmm_full$VCV[,1]*mglmm_full$VCV[,15])
VD_tmp <- mglmm_full$VCV[,9]/sqrt(mglmm_full$VCV[,8]*mglmm_full$VCV[,15])
habit_SL <- mglmm_full$VCV[,6]/sqrt(mglmm_full$VCV[,1]*mglmm_full$VCV[,36])
habit_tmp <- mglmm_full$VCV[,18]/sqrt(mglmm_full$VCV[,15]*mglmm_full$VCV[,36])
habit_VD <- mglmm_full$VCV[,12]/sqrt(mglmm_full$VCV[,8]*mglmm_full$VCV[,36])
VD_phenology <- mglmm_full$VCV[,11]/sqrt(mglmm_full$VCV[,29]*mglmm_full$VCV[,8])
habit_phenology <- mglmm_full$VCV[,30]/sqrt(mglmm_full$VCV[,29]*mglmm_full$VCV[,36])
SL_phenology <- mglmm_full$VCV[,5]/sqrt(mglmm_full$VCV[,29]*mglmm_full$VCV[,1])

variance_data <- data.frame(VD_SL, SL_tmp, VD_tmp, habit_SL, habit_tmp, habit_VD, VD_phenology, habit_phenology, SL_phenology )
names(variance_data) <- c("VD_SL", "SL_tmp", "VD_tmp", "habit_SL", "habit_tmp", "habit_VD", "VD_phenology", "habit_phenology", "SL_phenology")

#names(variance_data) <- c("r(Vessel_Diameter, Height)", "r(Height, Minimum temperature)", "r(Vessel diameter, Minimum temperature)", "r(Habit, Height)", "r(Habit, Minimum temperature)", "r(Habit, Vessel diameter)", "r(Vessel diameter, Leaf phenology)", "r(Habit, Leaf phenology)", "r(height, Leaf phenology)")

variance_data_gatherd <- tidyr::gather(variance_data, key, value, VD_SL, SL_tmp, VD_tmp, habit_SL, habit_tmp, habit_VD, VD_phenology, habit_phenology, SL_phenology, na.rm = FALSE, convert = FALSE)

palette_OkabeIto_black <- c("black", "magenta", "#009E73", "#F0E442", 
                            "#0072B2", "#D55E00", "#CC79A7", "cyan", "red")

m <- ggplot(variance_data_gatherd, aes(x = value, fill = key)) +
  geom_density(alpha = 0.5, colour = "transparent") +  # Setting colour to transparent removes the outline
  scale_fill_manual(values = palette_OkabeIto_black)

m
#############################
####PLOTS####################
ggsave("Fig3.pdf", plot = m, width = 10, height = 8, dpi = 300, path = "/home/suman/repo/Sec_wood_analyses/2024_Apr_11")
#############################
####################################################################################################################################
####################################################################################################################################
