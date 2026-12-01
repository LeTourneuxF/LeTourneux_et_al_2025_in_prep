rm(list=ls())
library(ggplot2)
library(tidyverse)
library(MCMCvis)


#Function for 'not in'
'%!in%' <- function(x,y)!('%in%'(x,y))

#Dataset identifier
datasets<-c('4-8','8-12','12-16')

results<-list()

# Loop over datasets
for(i in 1:length(datasets)){


# #Load results from 3 chains
c1r1<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain1/chain1_run1.RDS"))
c1r2<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain1/chain1_run2.RDS"))
c1r3<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain1/chain1_run3.RDS"))
c1r4<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain1/chain1_run4.RDS"))
c1r5<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain1/chain1_run5.RDS"))
c1r6<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain1/chain1_run6.RDS"))

c2r1<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain2/chain2_run1.RDS"))
c2r2<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain2/chain2_run2.RDS"))
c2r3<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain2/chain2_run3.RDS"))
c2r4<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain2/chain2_run4.RDS"))
c2r5<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain2/chain2_run5.RDS"))
c2r6<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain2/chain2_run6.RDS"))

c3r1<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain3/chain3_run1.RDS"))
c3r2<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain3/chain3_run2.RDS"))
c3r3<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain3/chain3_run3.RDS"))
c3r4<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain3/chain3_run4.RDS"))
c3r5<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain3/chain3_run5.RDS"))
c3r6<-readRDS(paste0("data/model_outputs/reduced_analysis_",datasets[i], "/result_chain3/chain3_run6.RDS"))


#Bind chain runs together
chain1<-rbind(c1r1,c1r2,c1r3,c1r4,c1r5,c1r6)
chain2<-rbind(c2r1,c2r2,c2r3,c2r4,c2r5,c2r6)
chain3<-rbind(c3r1,c3r2,c3r3,c3r4,c3r5,c3r6)

#If chains didn't run at the same speed, resize to smallest chain size
(dim1<-min(dim(chain1)[1],dim(chain2)[1],dim(chain3)[1]))

# Remove columns with no estimations (i.e. t=1 for capture, recovery, and their random time effects)
no_est<-as.numeric(which(c2r1[2,]==0))

#Range of iterations to keep for visualizing results
burn<-1000 #Convergence seems quite good past this point
range<-c(burn:dim1)

#Remove burnin from dataset
mcmc_results_burned<-list(chain1=chain1[burn:dim1,-c(no_est)],chain2=chain2[burn:dim1,-c(no_est)],chain3=chain3[burn:dim1,-c(no_est)])

#If we want to look at traceplots
# MCMCtrace(mcmc_results_burned,params = c("int.r.ad", 'sigma.r.ad', 
#                                          "int.r.juv", 'sigma.r.juv', 
#                                          'int.p', 'sigma.p', 
#                                          "phi.A", 'sigma.phiA',
#                                          "phi.J", 'sigma.phiJ', 
#                                          "beta.peakN",'beta.p.f','beta.hunt.ad','beta.hunt.juv','beta.p.L',
#                                          'paH','pjH', 'pjL',
#                                          'paE','pjE', 
#                                          'Sa.mean.p1', 'Sa.mean.p2','Sa.mean.p3'),
#           pdf=F,iter = (dim1-burn))

#Extract summaries for beta.peakN and phi.J
(param_summ<-MCMCsummary(mcmc_results_burned, params=c('beta.peakN','phi.J'))%>%
    rename(LCI=`2.5%`,median=`50%`,UCI=`97.5%`))
param_summ$param<-rownames(param_summ)
rownames(param_summ)<-NULL
#Compute model predictions
preds_peakN<-MCMCsummary(mcmc_results_burned, params=c('S.pred.peakN'))%>%
  dplyr::select(LCI=`2.5%`,mean,UCI=`97.5%`)

rownames(preds_peakN)<-NULL


#Compute range of peakN for predictions used in model
#load CR data
all.data<-readRDS(paste0("data/data_reduced_analysis_",datasets[i],".RDS")) #Have to do it each time since different individuals in each dataset

#Isolate peakN values used in model
peakN.values<-all.data$capt.hist.final%>%
  filter(ageB=='juv')%>%
  group_by(year)%>%
  dplyr::summarize(pN=mean(peakN))

#re-compute values used for preds of peakN effect on survival
mean_pheno<-178.1  #We kept the same values for scaling since otherwise impossible to compare betas across datasets
sd_pheno<-6.326463
peakN.values$peakN_scaled<-((peakN.values$pN-mean_pheno)/sd_pheno)
range.peakN.scaled=seq(from=min(peakN.values$peakN_scaled), to=max(peakN.values$peakN_scaled), length.out=100)


  
#Pack all information in a dataframe
effect_peakN<-cbind(preds_peakN, range.peakN.scaled)
names(effect_peakN)<-c('LCI','mean','UCI','range_peakN.scaled')

#Include peak nitrogen date on original variable scale
effect_peakN$peakN_original<-(range.peakN.scaled*sd_pheno)+mean_pheno

#Extract survival predictions for years with juveniles:
juv_surv<-MCMCsummary(mcmc_results_burned, params=c('Sj'))
colnames(juv_surv)<-c('surv.mean','sd_surv','LCI','med','UCI','Rhat','neff')
rownames(juv_surv)<-NULL

#Add info on data used for each analysis
param_summ$dataset   <- paste0(datasets[i]," days")
effect_peakN$dataset <- paste0(datasets[i]," days")
juv_surv$dataset     <- paste0(datasets[i]," days")

#Store into a list 
results[[i]]<-list(juv_surv=juv_surv,effect_peakN=effect_peakN,summary=param_summ)


}

#Bind rows of datasets together
result <- lapply(seq_along(results[[1]]), function(i) {
  dplyr::bind_rows(lapply(results, `[[`, i))
})


names(result)<-c('juv_surv', 'effect_peakN', 'summaries')

#saveRDS(result,'data/results_reduced_analysis.RDS')
