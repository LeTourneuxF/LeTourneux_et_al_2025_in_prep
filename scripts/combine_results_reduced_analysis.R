# This script combines results from the analysis of data where mismatch is controlled for 
# by restricting the dataset to few mismatch days
rm(list=ls())

library(ggplot2)
library(tidyverse)
library(MCMCvis)


#Load results from 3 models with reduced datasets
results_combined<-readRDS('~/recherche/these_FL/chap5/juvmismatch/analysis/analyse_reduite_no_mismatch/results_combined.RDS')



#Load model results from analysis of all data
#Function for 'not in'
'%!in%' <- function(x,y)!('%in%'(x,y))
res_12_16<-readRDS('~/recherche/these_FL/chap5/juvmismatch/analysis/analyse_reduite_no_mismatch/refined_Sj/mismatch_12_16/res_12_16.RDS')
res_8_12<-readRDS('~/recherche/these_FL/chap5/juvmismatch/analysis/analyse_reduite_no_mismatch/refined_Sj/mismatch_8_12/res_8_12.RDS')
res_4_8 <- readRDS('~/recherche/these_FL/chap5/juvmismatch/analysis/analyse_reduite_no_mismatch/refined_Sj/mismatch_4_8/res_4_8.RDS')
res_12_16$juv_surv$pheno<-'early'
res_8_12$juv_surv$pheno<-'mid'
res_4_8$juv_surv$pheno<-'late'

juv_surv<-rbind(res_12_16$juv_surv,res_8_12$juv_surv,res_4_8$juv_surv)

res_12_16$effect_peakN$pheno<-'early'
res_8_12$effect_peakN$pheno<-'mid'
res_4_8$effect_peakN$pheno<-'late'


effect_peakN<-rbind(res_12_16$effect_peakN,res_8_12$effect_peakN,res_4_8$effect_peakN)


res_12_16$summary$pheno<-'early'
res_8_12$summary$pheno<-'mid'
res_4_8$summary$pheno<-'late'

summaries<-rbind(res_12_16$summary,res_8_12$summary,res_4_8$summary)




ggplot(effect_peakN,
       aes(x=peakN_original,
           y=mean,fill=pheno))+
  geom_line(aes(lty=pheno))+
  #geom_line(aes(y=sim_effect), col='red', lty=2)+
  geom_ribbon(aes(ymax=UCI, ymin=LCI), alpha=0.3)+
  scale_x_continuous(name='Date of peak plant quality', limits=c(165,195))+
  scale_y_continuous(name='Juvenile survival\n', limits = c(0,1))+
  geom_point(data=juv_surv, aes(x=pN,y=surv.mean,col=factor(year)))+
  geom_errorbar(data=juv_surv, aes(x=pN,y=surv.mean, ymin=LCI,ymax=UCI), width=0)+
  #labs(tag='B')+
  #geom_smooth(data=check_ms_effect, aes(x=peakN,y=surv.mean), method=lm)+
  theme_classic()



years_dup<-juv_surv$year[which(duplicated(juv_surv$year))]


juv_surv_int<-juv_surv[which(juv_surv$year %in% years_dup),]



ggplot(effect_peakN,
       aes(x=peakN_original,
           y=mean,fill=pheno))+
  geom_line(aes(lty=pheno))+
  #geom_line(aes(y=sim_effect), col='red', lty=2)+
  geom_ribbon(aes(ymax=UCI, ymin=LCI), alpha=0.3)+
  scale_x_continuous(name='Date of peak plant quality', limits=c(165,195))+
  scale_y_continuous(name='Juvenile survival\n', limits = c(0,1))+
  geom_point(data=juv_surv_int, aes(x=pN,y=surv.mean,col=factor(year), shape=pheno), size=2)+
  geom_errorbar(data=juv_surv_int, aes(x=pN,y=surv.mean, ymin=LCI,ymax=UCI), width=0)+
  #labs(tag='B')+
  #geom_smooth(data=check_ms_effect, aes(x=peakN,y=surv.mean), method=lm)+
  theme_classic()

summaries$parameter<-rep(c('beta.peakN','phi.J'), times=3)
colnames(summaries)<-c('mean','sd','LCI','median','UCI','Rhat','n.eff','pheno','parameter')
rownames(summaries)<-NULL


(fig_pheno_beta_phiJ<-ggplot(data=summaries%>%filter(parameter=='phi.J'), aes(x=factor(pheno, levels=c('early','mid','late')),y=mean))+
    geom_point()+
    geom_errorbar(aes(ymin=LCI,ymax=UCI))+
    scale_x_discrete(name='Data selected in analysis', labels=c('high mismatch\n(12-16 days)','medium mismatch\n(8-12 days)','low mismatch\n(4-8 days)'))+
    scale_y_continuous(name='intercept juvenile survival (phi.J)'))

(fig_pheno_beta_peakN<-ggplot(data=summaries%>%filter(parameter=='beta.peakN'), aes(x=factor(pheno, levels=c('early','mid','late')),y=mean))+
    geom_point()+
    geom_errorbar(aes(ymin=LCI,ymax=UCI))+
    scale_x_discrete(name='Data selected in analysis', labels=c('high mismatch\n(12-16 days)','medium mismatch\n(8-12 days)','low mismatch\n(4-8 days)'))+
    scale_y_continuous(name='Effect of phenology (beta_NDVI50)'))




result_combined<-list(juv_surv=juv_surv, effect_peakN=effect_peakN, summaries=summaries)

colnames(result_combined$effect_peakN)<-c('LCI','mean','UCI','range_peakN.scaled','peakN_original','pheno')





#saveRDS(result_combined,'~/recherche/these_FL/chap5/juvmismatch/analysis/analyse_reduite_no_mismatch/results_combined.RDS')
