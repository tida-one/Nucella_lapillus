#!/shared/software/miniconda/envs/r-3.5.1/bin/Rscript

#################################################################################################################################
#################################################################################################################################
#####                                                                                                                       #####
#####    This file is part of Demographic Inferences with Linked Selection : DILS.                                          #####
#####                                                                                                                       #####   
#####    DILS is free software: you can redistribute it and/or modify                                                       #####
#####    it under the terms of the GNU General Public License as published by                                               #####
#####    the Free Software Foundation, either version 3 of the License, or                                                  #####
#####    (at your option) any later version.                                                                                #####
#####                                                                                                                       #####    
#####    DILS is distributed in the hope that it will be useful,                                                            #####
#####    but WITHOUT ANY WARRANTY; without even the implied warranty of                                                     #####
#####    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the                                                      #####
#####    GNU General Public License for more details.                                                                       #####
#####                                                                                                                       #####    
#####    You should have received a copy of the GNU General Public License                                                  #####
#####    along with DILS.  If not, see <https://www.gnu.org/licenses/>.                                                     #####
#####                                                                                                                       #####    
#####    Please send bugreports with examples or suggestions to                                                             #####
#####    camille.roux@univ-lille.fr                                                                                         #####
#####                                                                                                                       #####    
#####    Or write a post on https://groups.google.com/forum/#!forum/dils---demographic-inferences-with-linked-selection     #####
#####                                                                                                                       #####
#################################################################################################################################
#################################################################################################################################

library('dplyr')
library('abcrf')
library('viridis')
library('data.table')
library('tidyr')
library(factoextra)

sub_dir_sim="01.results"
nSubdir=3
ncores=4
ntree = 1000
# colors
coul = c('#ffffcc', '#c7e9b4', '#7fcdbb', '#41b6c4', '#1d91c0', '#225ea8', '#0c2c84')
coul = colorRampPalette(coul)
# observed data
ss = c(1:11, 14:23, 28:31, 40, 41)
obs_ss = read.table(paste(sub_dir_sim, '/ABCstat.txt', sep=''), h=T)#[, ss] # global statistics over all loci (avg and std)
#obs_sfs = read.table(paste(timeStamp, '/ABCjsfs.txt', sep=''), h=T)
ss_obs = cbind(obs_ss)

# simulated data
topologies = c('topo1','topo2')
models = c('IM_botN', 'SI_botN')
topo_mods = paste0(sort(rep(topologies, length(models))),"_",models)
migration = c('migration', 'migration', 'migration', 'migration', 'isolation', 'isolation', 'isolation', 'isolation', 'migration', 'migration', 'migration', 'migration', 'isolation', 'isolation')
homoM = c('1M', '1M', '2M', '2M', 'null', 'null', 'null', 'null', '1M', '1M', '2M', '2M', 'null', 'null')
homoN = c('1N', '2N', '1N', '2N', '1N', '2N', '1N', '2N', '1N', '2N', '1N', '2N', '1N', '2N')


listfiles <- list.files(pattern="priorfile.txt.gz", recursive=T, full.names=T)
listsimul <- list.files(pattern="ABCstat.txt.gz", recursive=T, full.names=T)

models_rep <- basename(dirname(listfiles))
models <- models <- gsub("_rep.*$", "",models_reps)

priors <- lapply(listfiles, fread)
simuls <- lapply(listsimul, read.table, header=T) #slower but at least treats the data correctly 
#find script "daf.R" on my external drive

# convert to data.frame for PCA
simuls.df <- do.call(rbind.data.frame, simuls)


# remove uninformative statistics: those with no variation
ss_2_remove = 1
for(i in 2:ncol(all_models_sim)){
	if( sd(all_models_sim[, i] )<1e-5 ){
		ss_2_remove = c(ss_2_remove, i)
	}
}

ss_2_remove = unique(ss_2_remove)

print(colnames(all_models_sim)[-ss_2_remove])

summary_modelComp = NULL # ex: c('migration_vs_isolation', 'IM_vs_AM', 'Mhomo_vs_Mhetero', 'Nhomo_vs_Nhetero')
summary_bestModel = NULL # ex: c('migration', 'IM', 'Mhetero', 'Nhetero')
summary_proba = NULL # ex: c(0.9, 0.6, 0.8, 0.7)

# model comparison #0 --> two models: topology1 versus topology2
modIndexes = NULL
for(i in 1:length(topo_mods)){
	modIndexes = c(modIndexes, rep(topo_mods[i], nrow(ss_sim[[topo_mods[i]]])))
}

modIndexes = as.factor(modIndexes)

modIndexes0<- as.data.frame(modIndexes) %>% separate(modIndexes, c("topo"), "_")%>% as.vector()
modIndexes0<-as.factor(modIndexes0$topo)

#same idea but with topologies before migration first
all_models <- all_models_sim %>% select(!(starts_with("Gmin"))) %>% select(!(starts_with("Gmax")))
mod_topo = abcrf(modIndexes0~., data = data.frame(modIndexes0, all_models_sim[, -ss_2_remove]), ntree = ntree, paral = T, ncores = ncores)
ss_obs <- ss_obs %>% select(!(starts_with("Gmin"))) %>% select(!(starts_with("Gmax")))
predicted_topo = predict(mod_topo, data.frame(ss_obs[, -ss_2_remove]), training=data.frame(modIndexes0, all_models_sim[, -ss_2_remove]), ntree = ntree, paral = T, ncores = ncores)

#mod_topo = abcrf(modIndexes~., data = data.frame(modIndexes, all_models_sim[, -ss_2_remove]), ntree = ntree, paral = T, ncores = ncores)
#predicted_model_topo = predict(mod_topo, data.frame(ss_obs[, -ss_2_remove]), training=data.frame(modIndexes, all_models_sim[, -ss_2_remove]), ntree = ntree, paral = T, ncores = ncores)

outfile="modelchoice.txt"
write('\n#####\n\nMODEL COMPARISON #0: topology1  versus topology2', outfile, append=T)
write('#confusion matrix:', outfile, append=T)
write.table(mod_topo$model.rf$confusion.matrix, outfile, append=T, col.names=T, row.names=T, sep='\t', quote=F)
write(paste('\n#best model: ', predicted_topo$allocation, sep=''), outfile, append=T)
write(paste('#proba best model: ', predicted_topo$post.prob, sep=''), outfile, append=T)
write('\n#votes:', outfile, append=T)
write.table(t(as.matrix(predicted_topo$vote, ncol=1)), outfile, append=T, col.names=F, row.names=T, sep='\t', quote=F)

summary_modelComp = c(summary_modelComp, 'topo1 versus topo2')
summary_bestModel = c(summary_bestModel, as.character(predicted_topo$allocation))
summary_proba = c(summary_proba, predicted_topo$post.prob)

#### ACP
rm(all)
all <- rbind(ss_obs[,-1],all_models_sim[,-1])

m <- c(as.factor("obs"), modIndexes0)

varimp30 <- data.frame(sort(mod_topo$model.rf$variable.importance, decreasing=T)) %>% head(n=30) %>% row.names
varimp20 <- data.frame(sort(mod_topo$model.rf$variable.importance, decreasing=T)) %>% head(n=20) %>% row.names
varimp10 <- data.frame(sort(mod_topo$model.rf$variable.importance, decreasing=T)) %>% head(n=10) %>% row.names

all <- all %>% select(varimp10[c(-1)])

pca <- prcomp(all)
p <- fviz_pca_ind(pca, label="none", habillage=m)

pdf(file="pca_topo.pdf")
p
dev.off()

if(predicted_topo$allocation=='topo1'){
  all_models_sim1 <- cbind(as.data.frame(modIndexes),all_models_sim) %>%
       filter(str_detect(modIndexes, "^topo1_")) %>% 
       separate(modIndexes, c("NA","migration","NA1","NA2"), "_")  %>% select(!starts_with("NA"))
}else{
  all_models_sim1 <- cbind(as.data.frame(modIndexes),all_models_sim) %>%
       filter(str_detect(modIndexes, "^topo2_")) %>% 
       separate(modIndexes, c("NA","migration","NA1","NA2"), "_")  %>% select(!starts_with("NA"))
}

   modIndexes0 <- select(all_models_sim1, migration) #%>% as.vector()
   modIndexes0 <- as.vector(modIndexes0$migration)
   modIndexes0 <- as.factor(modIndexes0)

   all_models_sim1 <- select(all_models_sim1, -migration) 

dim(all_models_sim1)
dim(modIndexes0)
summary(modIndexes0)

mod_iso_mig = abcrf(modIndexes0~., data = data.frame(modIndexes0, all_models_sim1[, -ss_2_remove]), ntree = ntree, paral = T, ncores = ncores)
predicted_model_iso_mig = predict(mod_iso_mig, data.frame(ss_obs[, -ss_2_remove]), training=data.frame(modIndexes0, all_models_sim1[, -ss_2_remove]), ntree = ntree, paral = T, ncores = ncores)




write('\n#####\n\nMODEL COMPARISON #1: migration versus isolation', outfile, append=T)
write('#confusion matrix:', outfile, append=T)
write.table(mod_iso_mig$model.rf$confusion.matrix, outfile, append=T, col.names=T, row.names=T, sep='\t', quote=F)
write(paste('\n#best model: ', predicted_model_iso_mig$allocation, sep=''), outfile, append=T)
write(paste('#proba best model: ', predicted_model_iso_mig$post.prob, sep=''), outfile, append=T)
write('\n#votes:', outfile, append=T)
write.table(t(as.matrix(predicted_model_iso_mig$vote, ncol=1)), outfile, append=T, col.names=F, row.names=T, sep='\t', quote=F)

summary_modelComp = c(summary_modelComp, 'migration versus isolation')
summary_bestModel = c(summary_bestModel, as.character(predicted_model_iso_mig$allocation))
summary_proba = c(summary_proba, predicted_model_iso_mig$post.prob)

## visualise the difference among model
all <- rbind(ss_obs[,-1],all_models_sim1[,-1])

m <- c(as.factor("obs"), modIndexes0)

varimp30 <- data.frame(sort(mod_iso_mig$model.rf$variable.importance, decreasing=T)) %>% head(n=30) %>% row.names
varimp20 <- data.frame(sort(mod_iso_mig$model.rf$variable.importance, decreasing=T)) %>% head(n=20) %>% row.names
varimp10 <- data.frame(sort(mod_iso_mig$model.rf$variable.importance, decreasing=T)) %>% head(n=10) %>% row.names

all <- all %>% select(varimp10[c(-1)])

pca <- prcomp(all)
p <- fviz_pca_ind(pca, label="none", habillage=m)

pdf(file="pca_mod_iso_mig.pdf")
p
dev.off()



### part on bottleneck vs constant size:
if(bottleneck == "YES" ){
b1=read.table("sims/BOT/IM_botY_topo1_rep3/ABCstat.txt.gz",h=T)
b2=read.table("sims/BOT/topo1_IM_1M_1N_botY_rep2//ABCstat.txt.gz",h=T)
bott=rbind(b1,b2)

b1 <- read.table("01.results/topo2_IM_botY_rep1/ABCstat.txt.gz",h=T)
b2 <- read.table("01.results/topo2_IM_botY_rep2/ABCstat.txt.gz",h=T)
b3 <- read.table("01.results/topo2_IM_botY_rep3/ABCstat.txt.gz",h=T)

bott=rbind(b1,b2,b3)
IM = all_models_sim1[1:30000,]
all_models_sim2 = rbind(IM,bott)

w=as.factor(rep("bott",30000))
ww=c(modIndexes0[1:30000],w)
ww = droplevels(ww)

w1=as.factor(rep(c("constant","bott"),each=30000))

ss_2_remove = 1
for(i in 2:ncol(all_models_sim2)){
    if( sd(all_models_sim2[, i] )<8e-5 ){
        ss_2_remove = c(ss_2_remove, i)
    }
}


mod_bott_mig = abcrf(ww~., data = data.frame(ww, all_models_sim2[, -ss_2_remove]), ntree = ntree, paral = T, ncores = ncores)
predicted_model_bott_mig = predict(mod_bott_mig, data.frame(ss_obs[, -ss_2_remove]), training=data.frame(ww, all_models_sim2[, -ss_2_remove]), ntree = ntree, paral = T, ncores = ncores)

write('\n#####\n\nMODEL COMPARISON #2: constrant versus bottleneck', outfile, append=T)
write('#confusion matrix:', outfile, append=T)
write.table(mod_bott_mig$model.rf$confusion.matrix, outfile, append=T, col.names=T, row.names=T, sep='\t', quote=F)
write(paste('\n#best model: ', predicted_model_bott_mig$allocation, sep=''), outfile, append=T)
write(paste('#proba best model: ', predicted_model_bott_mig$post.prob, sep=''), outfile, append=T)
write('\n#votes:', outfile, append=T)
write.table(t(as.matrix(predicted_model_bott_mig$vote, ncol=1)), outfile, append=T, col.names=F, row.names=T, sep='\t', quote=F)


#### ACP
rm(all)
all <- rbind(ss_obs[,-1],all_models_sim2[,-1])

m <- c(as.factor("obs"), w1)

varimp30 <- data.frame(sort(mod_bott_mig$model.rf$variable.importance, decreasing=T)) %>% head(n=30) %>% row.names
varimp20 <- data.frame(sort(mod_bott_mig$model.rf$variable.importance, decreasing=T)) %>% head(n=20) %>% row.names
varimp10 <- data.frame(sort(mod_bott_mig$model.rf$variable.importance, decreasing=T)) %>% head(n=10) %>% row.names

all <- all %>% select(varimp10[c(-1)])

pca <- prcomp(all)
p <- fviz_pca_ind(pca, label="none", habillage=m)

pdf(file="pca_bottY_bottN.pdf")
p
dev.off()

