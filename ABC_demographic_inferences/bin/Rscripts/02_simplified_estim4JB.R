library(abcrf)
library(nnet)
library(ggplot2)
library(ggpubr)

### read priorfile from IM BOT
p1 <- read.table("01.results/topo2_IM_botN_rep1/priorfile.txt.gz",h=T)
p2 <- read.table("01.results/topo2_IM_botN_rep2/priorfile.txt.gz",h=T)
p3 <- read.table("01.results/topo2_IM_botN_rep3/priorfile.txt.gz",h=T)

prior <- rbind(p1,p2,p3) #swap order since in the ABCstat we bind(rep3 and rep2) first

params_sims<-list(prior)
model="IM"
model="topo2_IM_botN"
names(params_sims) <- "topo2_IM_botN"

nparams <- ncol(prior)
ss_sim <- list(IM)
names(ss_sim) <- "topo2_IM_botN"

#name of ABCstat is "bot" here
nPosterior=1000

### other stuf was read already during the model comp so in theory we don't need it again
# inferences
target_rf = ss_obs 

# RANDOM FOREST	
sim_training = 1:30000 # in case of debug
params_model_rf = as.matrix(params_sim[[model]][sim_training,]) # in case of debug
stats_model_rf = ss_sim[[model]][sim_training, ] # in case of debug


write("param\tHPD2.5%\tmedian\tHPD%97.5", paste(sub_dir_sim, '/posterior_summary_RandomForest_', '.txt', sep=''), append=F)
res_rf = list()
header_RF = NULL # contains the header of the file posterior_RandomForest
estimates_RF = NULL # contains the point estimates of the posterior_RandomForest
for(i in 1:nparams){
    parameter = params_model_rf[,i]
    data = data.frame(parameter, stats_model_rf)
    mod = regAbcrf(parameter~., data, ntree=1000, paral=T, ncores=ncores)
    estimate = predict(mod, target_rf, data, paral=T, ncores=ncores)

    param_name = colnames(params_sim[[model]])[i]
    res_rf[[param_name]] = list()
    res_rf[[param_name]][['expectation']] = estimate$expectation
    res_rf[[param_name]][['variance']] = estimate$variance
    res_rf[[param_name]][['quantile025']] = estimate$quantiles[,1]
    res_rf[[param_name]][['quantile975']] = estimate$quantiles[,2] 
    write(paste(c(param_name, round(estimate$quantiles[1],5), 
                          round(estimate$expectation, 5), 
                          round(estimate$quantiles[2],5)), 
            collapse="\t"), 
      paste(sub_dir_sim, '/posterior_summary_RandomForest_', '.txt', sep=''), append=T)
    
    header_RF = c(header_RF, param_name)
    estimates_RF = cbind(estimates_RF, estimate$expectation)
}

colnames(estimates_RF) = header_RF    
write.table(estimates_RF, paste(sub_dir_sim, '/posterior_RandomForest_', '.txt', sep=''), sep="\t", col.names=T, row.names=F, quote=F )
    
res_tot = list()

if(do_nnet == TRUE){    
    source("functions.R")
    # NEURAL NETWORK
    target = matrix(as.numeric(unlist(ss_obs)), nrow=1)
    x = matrix(as.numeric(unlist(params_sim[[model]])), byrow=F, ncol=ncol(params_sim[[model]]))

    sumstat = matrix(as.numeric(unlist(ss_sim[[model]])), byrow=F, ncol=ncol(ss_sim[[model]]))
    transf_obs = rep("logit", ncol(params_sim[[model]]))
    
    for(param_i in 1:ncol(x)){
        prior_values = sample(x[,param_i], 1000, replace=T)
        if(min(x[,param_i]) <= 0){
            transf_obs[param_i] = 'none'
        }else if(length(table(prior_values)) <= 3){
                transf_obs[param_i] = 'log'
        }
    }
    
    bb = rbind(apply(x, MARGIN=2, FUN="min"), apply(x, MARGIN=2, FUN="max"))
    
    res = abc_nnet_multivar(target=target, 
                            x=x, 
                            sumstat=sumstat, 
                            tol=nPosterior/nrow(x), 
                            rejmethod=F, 
                            noweight=F, 
                            transf=transf_obs, 
                            bb=bb, 
                            nb.nnet=10, 
                            size.nnet=10, 
                            trace=T)

    posterior = res$x
    colnames(posterior) = colnames(params_sim[[model]])
    write.table(posterior, paste(sub_dir_sim, '/posterior_', '.txt', sep=''), row.names=F, col.names=T, sep='\t', quote=F)
    res_tot[['neural_network']] = posterior    
}

res_tot[['random_forest']] = res_rf

# plot pdf
theme_set(theme_classic())
figure = list()

for(i in 1:nparams){
    param_name = colnames(params_sim[[model]])[i]
    
    scale = 1
    if(param_name == 'N_pop1' || param_name == 'N_pop2' || param_name == 'N_pop3' || param_name == 'Na_23' || param_name == 'Na'){
        scale = Nref
    }else if(param_name == 'Tsplit' || param_name == 'Tam' || param_name == 'Tsc' || param_name == 'Tsplit_23' || param_name == 'imebottleneck_1' || param_name == 'Timebottleneck_2' || param_name == 'Timebottleneck_3' || param_name == 'Tdem1' || param_name == 'Tdem2'){ scale = 4*Nref }
    
    prior = x[,i] * scale
    posterior = res$x[,i] * scale
    prior = data.frame(x = prior, label=rep('prior', length(prior)))
    posterior = data.frame(x = posterior, label=rep('posterior', length(posterior)))
    df=rbind(prior, posterior)
    rf_estimate = as.numeric(res_rf[[param_name]][['expectation']]) * scale
    rf_estimate_inf = as.numeric(res_rf[[param_name]][['quantile025']]) * scale
    rf_estimate_sup = as.numeric(res_rf[[param_name]][['quantile975']]) * scale
    
    
    pp = ggdensity(df, x='x', fill='label') +
        theme(axis.text=element_text(size=15), axis.title=element_text(size=15), legend.text=element_text(size=15)) +
#        geom_vline(xintercept = rf_estimate, color = "black", size=1.25) +
#        geom_vline(xintercept = rf_estimate_inf, color = "black", size=0.25, linetype="dashed") +
#        geom_vline(xintercept = rf_estimate_sup, color = "black", size=0.25, linetype="dashed") +
        labs(fill = "") +
        scale_x_continuous(name = param_name) +
        scale_y_continuous(name = 'density') +
        scale_fill_manual(values = c("#f7f7f7", "#f1a340"))
    
    figure[[param_name]] = pp
}
ggarrange(plotlist=figure, common.legend = TRUE, labels='AUTO', align='hv')
ggsave(paste(sub_dir_sim, '/posterior_',  '.pdf', sep=''), bg='white', width=20, height=10)
