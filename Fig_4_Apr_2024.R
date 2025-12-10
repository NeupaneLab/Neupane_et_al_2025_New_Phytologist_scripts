rm(list=ls())
setwd("/home/suman/repo/Sec_wood_analyses/Jun26")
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

tax <- taxonlookup::plant_lookup()


#GBMBphylo<-read.newick("Vascular_Plants_rooted.dated.tre")
GBMBphylo<-read.newick("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig4/GBMB.tre")

tree <- multi2di(reorder(GBMBphylo, 'postorder'))
tree$edge.length[tree$edge.length==0] <- .Machine$double.eps
growth_form<-read.table("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig4/GlobalWoodinessDatabase_Zanne_2014.txt",header=TRUE, sep=",", row.names=NULL)
conduit_diamter<-read.table("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig4/CombinedGFConduit.csv",header=TRUE, sep=",", row.names=NULL)
growth_form$gs<-gsub(" ","_",growth_form$gs)
growth_form <- growth_form[, c(1, 2)]

conduit_diamter$gs<-gsub(" ","_",conduit_diamter$gs)
conduit_diamter <- conduit_diamter[, c(1,3)]


plant_height <- read.table("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig4/pnas.csv", header=TRUE, sep=",", row.names=NULL)
#plant_height$Binomial <- gsub(" ","_",plant_height$Binomial)
plant_height <- plant_height[, c(1,7)]
tl <- make.treedata(tree, plant_height)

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

dat <- td_eudicots[['woodiness']]
root_pi <- setNames(c(1.0,0.0),c("W","H"))

tp <- data.frame(dat)
data1 <- cbind(td_eudicots$phy$tip.label, tp)

data1$dat <- revalue(data1$dat, c("H" = 0, "W" = 1))


#marginal_root_0100pp <- corHMM(td_eudicots$phy, data1, rate.cat =2,  node.states="marginal", optim.method=c("subplex"), p=NULL, root.p=c(0,1,0,0),  ip=NULL, nstarts=10,
#                            n.cores=10, sann.its=5000, diagn=FALSE)
#saveRDS(marginal_root_0100pp, "marginal_root_0100pp")

##get corHMM reconstructions
pp <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig4/marginal_root_0100pp")

phy.map <- pp$phy
phy <- mergeSimmap(phy.map, drop.regimes=TRUE)
prob.mat <- pp$tip.states
class(phy)
rownames(prob.mat) <- phy$tip.label
colnames(prob.mat) <- 1:4

testlist <- prob.mat

Q <- pp$solution
Q[is.na(Q)] <- 0
#Q[1,1] <- -1*sum(Q[1,]) - sum(Q[1,])
diag(Q) <- -1*apply(Q, 1, sum)
apply(Q,1,sum)
rownames(Q) <- colnames(Q) <- 1:4

#strees <- list()
#i = length(strees)
#library(foreach)
#library(doParallel)
#registerDoParallel(cores=50)
#strees <- foreach(i=1:25) %dopar% {
#  make.simmap(phy, x=prob.mat, nsim=1, Q=Q, pi=c(0,1,0,0))
#}
#saveRDS(strees, "simmaps_Nov19_2019.RDS")

#simmaps <- readRDS("simmaps_Nov19_2019.RDS")
#plotSimmap(simmaps[[1]], ftype="off")
#pdf("simmaps_Jun14.pdf")
#par(mfrow=c(3,3))
#lapply(simmaps, function(x) plotSimmap(x, ftype="off"))
#dev.off()

##getting tip 4 states data for bayou
simmaps <- readRDS("/media/HDSSD1/suman/final_rawfiles_May2_2024/Fig4/Vascular_Plants_rooted_100.RDS")

DF <- prob.mat
x <- rownames(DF)
y <- data.frame(colnames(DF)[apply(DF,1,which.max)])
dat4 <- cbind(x,y)

colnames(dat4) <- c("Sp", "habit")
tre1 <- as.phylo(phy.map)

td1 <- make.treedata(tre1, dat4)


dat4 <- td1[['habit']]

# simmap2bayou <- function(simmap){
#   stree <- reorderSimmap(simmap, "postorder")
#   sb <- do.call(c, lapply(1:length(stree$maps), function(x) rep(x, length(stree$maps[[x]])-1)))
#   t2 <- as.numeric(as.factor(do.call(c, lapply(1:length(stree$maps), function(x) names(stree$maps[[x]])[-1]))))
#   loc <- unname(do.call(c, lapply(1:length(stree$maps), function(x) cumsum(stree$maps[[x]])[-length(stree$maps[[x]])]))-.Machine$double.eps)
#   #stree <- stree[-c(6:8)]
#   class(stree) <- "phylo"
#   return(list(simmap=stree, pars=list(k=length(sb), ntheta=max(t2), sb=sb, t2=t2, loc=loc)))
# }

#sb = a vector of branches with shifts 
#t2 = a vector of theta/regime indices indicating which theta/regime is present after the shift).
simmap2bayou <- function(simmap){
  
  #test start
  #simmap <- simmaps[[20]]
  #plotSimmap(simmaps[[20]], ftype="off")
  #test end
  
  stree <- reorderSimmap(simmap, "postorder")
  sb <- do.call(base::c, lapply(1:length(stree$maps), function(x) rep(x, length(stree$maps[[x]])-1)))
  t2 <- as.numeric(as.factor(do.call(base::c, lapply(1:length(stree$maps), function(x) names(stree$maps[[x]])[-1]))))
  loc <- unname(do.call(base::c, lapply(1:length(stree$maps), function(x) cumsum(stree$maps[[x]])[-length(stree$maps[[x]])]))-.Machine$double.eps)
  #stree <- stree[-c(6:8)]
  class(stree) <- "phylo"
  return(list(simmap=stree, pars=list(k=length(sb), ntheta=max(t2), sb=sb, t2=t2, loc=loc)))
}



recodeSimmap <- function(pars, tree){
  dum <- setNames(rep(0, length(tree$tip.label)), tree$tip.label)
  cache <- bayou:::.prepare.ou.univariate(tree, dum)
  #bayou:::.pars2map(pars, cache)
  #simmap <- pars2simmap(pars, tree)$tree
  simmap <- tree
  regnames <- lapply(simmap$maps, names)
  regnames_recode <- lapply(regnames, function(x) recode(x, '1'="H", '2'="Ws", '3'="H", '4'="Wf"))
  regnames_recode <- lapply(regnames_recode, function(x) recode(x, 'H'="2", 'Ws'="1", 'Wf'="3"))
  new_tree <- simmap
  new_tree$maps <- lapply(1:length(new_tree$maps), function(x){names(new_tree$maps[[x]]) <- regnames_recode[[x]]; new_tree$maps[[x]]})
  new_pars <- simmap2bayou(new_tree)$pars
  result <- list(new_pars, new_tree)
  return(result)
  
}


#############################################

prior_list1 <- list()
startpar_list1 <- list()
tree_list1 <- list()
dat_list1 <- list()
table_list1 <- list()


for(m in 1:length(simmaps)) {
  simmap <- simmaps[[m]]
  
  truepars <- simmap2bayou(simmap)
  #truepars$pars <- recodeSimmap(truepars$pars, truepars$simmap)
  #class(tree) <- "phylo"
  #plotBayoupars(new_pars, tree)
  #print(truepars)
  #bayoucheck <- pars2simmap(truepars$pars, tree=truepars$simmap)
  Hdropped_topo <- drop.tip.simmap(simmap, names(dat4)[which(dat4==1)])
  Hdropped_topo <- drop.tip.simmap(Hdropped_topo, names(dat4)[which(dat4==3)])
  
  obspars <- simmap2bayou(Hdropped_topo)
  td2 <- make.treedata(as.phylo(Hdropped_topo), conduit_diamter)
  td2$phy <- drop.tip.simmap(Hdropped_topo, Hdropped_topo$tip.label[!(Hdropped_topo$tip.label %in% td2$phy$tip.label)])
  
  td2 <- mutate(td2, lnVs = log(vesselSize))
  
  
  #td2 <- mutate(td2, lnVs = log(td2[['vesselSize']]))
  #phenogram(td2$phy, log(td2[['vesselSize']]), ftype="off")
  
  tree <-td2$phy
  dat <- td2[['lnVs']]
  #dat <- td2$lnVs
  truepars <- simmap2bayou(td2$phy)
  new_pars1 <- truepars$pars
  
  result_recode <- recodeSimmap(new_pars1, tree)
  #class(tree) <- "phylo"
  #plotBayoupars(new_pars2, tree, show.tip.label = FALSE)
  truepars$pars <- result_recode[[1]]
  phylo3maps <- result_recode[[2]]
  
  
  tipedges2 <- which(phylo3maps$edge[,2] <= length(phylo3maps$tip.label))
  reg2 <- sapply(phylo3maps$maps[tipedges2], function(x) names(x)[length(x)])
  table(reg2)
  
  #phylo3maps <- as.phylo(phylo3maps)
  truepars$simmap <-phylo3maps
  tree <- phylo3maps
  priorOU <- make.prior(tree,
                        dists=list(dalpha="dhalfcauchy", dsig2="dhalfcauchy",
                                   dk="fixed",dsb="fixed", dloc="fixed", dtheta="dnorm"),
                        #dk="fixed",dsb="fixed", dloc="fixed", dtheta="dunif"),
                        param=list(dalpha=list(scale=0.1), dsig2=list(scale=0.1),
                                   dk="fixed", dsb="fixed", dloc="fixed",
                                   #dtheta=list(min= -13.5, max = 2.5)),
                                   #dtheta=list(mean=mean(dat), sd=1.5*sd(dat))),
                                   dtheta=list(mean=mean(dat), sd=5.0)),
                        fixed=list(k=truepars$pars$k, ntheta=truepars$pars$ntheta, sb=truepars$pars$sb, loc=truepars$pars$loc, t2=truepars$pars$t2)
  )
  
  
  startpars <- truepars$pars #priorSim(priorOU, tree, plot=TRUE)$pars[[1]]
  startpars$alpha <- 0.1
  startpars$sig2 <- 0.1
  startpars$theta <- rep(-2.0, 3)
  #table(bayou:::.tipregime(startpars, tree))
  
  #new_pars2 <- recodeSimmap(startpars, tree)
  #class(tree) <- "phylo"
  #plotBayoupars(new_pars, tree, show.tip.label = FALSE)
  #startpars <- new_pars2
  
  #saveRDS(startpars, file="startpars.rds")
  #saveRDS(tree, file = "tree.rds")
  prior_list1[[m]] <- priorOU
  startpar_list1[[m]] <- startpars
  tree_list1[[m]] <- tree
  dat_list1[[m]] <-dat
}


registerDoParallel(cores=20)
res <- foreach(i=1:length(prior_list1)) %dopar% {
  #mcmcOU <- bayou.makeMCMC(tree, dat, SE=0, prior=priorOU, startpar=startpars, plot.freq=NULL, perform.checks = FALSE) # Set up the MCMC
  mcmcOU <- bayou.makeMCMC(tree_list1[[i]], dat_list1[[i]], SE=0, prior=prior_list1[[i]], startpar=startpar_list1[[i]],plot.freq=NULL, perform.checks = FALSE)  
  #new.dir="/home/suman/repo/Sec_wood_analyses/Jun10/outp", outname=paste("modelOU_Wed12", i,".rds",sep=""), plot.freq=NULL, perform.checks = FALSE) # Set up the MCMC
  
  mcmcOU$run(20000)
  
  chainOU <- mcmcOU$load()
  saveRDS(chainOU,paste("/home/suman/repo/Sec_wood_analyses/Nov20/outp/chain", i, ".rds", sep=""))
  saveRDS(mcmcOU,paste("/home/suman/repo/Sec_wood_analyses/Nov20/outp/mcmc", i, ".rds", sep=""))
}

setwd("/media/HDSSD1/suman/Nov20/outp_4states")
filenames <- list.files()
chainsOU <- lapply(filenames[grep("chain", filenames)][c(1:100)], readRDS)

pdf("OU_Jun23_norm5sd.pdf")

par(mfrow=c(3,3))
for(i in 1:length(chainsOU)){
  theta <- do.call(rbind, chainsOU[[i]]$theta)
  plot(c(0,length(chainsOU[[i]]$gen)), c(-8,-3),type="n",xlab="generations", ylab="trait" )
  lapply(1:3, function(x) lines(1:nrow(theta), theta[,x], col=c("blue", "green3", "red" )[x]))
}

dev.off()


#pdf("OU_Jun23_density.pdf")
blue <- c()
green <- c()
red <- c()
for(i in 1:length(chainsOU)){
  theta <- do.call(rbind, chainsOU[[i]]$theta)
  blue <- c(blue, tail(theta[,1], 1500))
  green <- c(green, tail(theta[,2], 1500))
  red <- c(red, tail(theta[,3], 1500))
  
}

blue <- sapply(blue, function(x){2*(sqrt(exp(x)/pi))})
green <- sapply(green, function(x){2*(sqrt(exp(x)/pi))})
red <- sapply(red, function(x){2*(sqrt(exp(x)/pi))})

#dev.off()

#############################
####PLOTS####################
#############################
pdf("Figure4.pdf")

plot(density(red), col = "red", ylim= c(0.0, 115),yaxt = "n", xaxt = "n", xlab = "Vessel diameter (mm)", cex.lab=1.2, frame.plot = FALSE, main="Vessel diameter density plots", lwd =1.5)
axis(1, at = seq(-0.007,0.4, by= 0.01))

lines(density(green), col = "green3", lwd = 1.5)
lines(density(blue), col = "blue", lwd = 1.5)
rug(blue, col = "blue", line= -1)
rug(green, col = "green3", line = -0.5)
rug(red, col = "red")

abline(v = 0.044, lty = "dotted", lwd = 1.6)
abline(v = mean(green), lty = "dotted", col = "green3", lwd = 1.0)
#abline(v = quantile(green, 0.05), col = "green3", lty = "dotted", lwd = 0.8)
#abline(v = quantile(green, 0.95), col = "green3", lty = "dotted", lwd = 0.8)
shade(density(green) , c(quantile(green, 0.05),quantile(green, 0.95)) )
legend("topright", legend=c("Herbaceous", "Fast woody", "Slow woody"),col=c("green3", "red", "blue"), lty=1, cex=1.0, box.lty=0, lwd = 2.0)
text(0.044, 110, labels = "Freezing threshold", pos = 3, cex = 0.9) 
dev.off()
#############################






