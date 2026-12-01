rm(list=ls())

library(ggplot2)
library(tidyverse)
library(MCMCvis)
library(showtext)
font_families()
font_add(family='Selawik',regular = 'C:\\Users\\Frederic\\AppData\\Local\\Microsoft\\Windows\\Fonts\\selawik.semilight.ttf',bold='C:\\Users\\Frederic\\AppData\\Local\\Microsoft\\Windows\\Fonts\\selawik.semibold.ttf')
showtext_auto()
library(gridExtra)

#Load results from 3 models with reduced datasets
results_combined<-readRDS('~/recherche/these_FL/chap5/Submission_GCB/data/results_reduced_analysis.RDS')


setwd('~/recherche/these_FL/chap5')

#Load model results from analysis of all data
#Function for 'not in'
'%!in%' <- function(x,y)!('%in%'(x,y))

wd.save<-'~/recherche/these_FL/chap5/juvmismatch/analysis/with_WAIC/p_het_N_pheno_WAIC/'


# #Load results from 3 chains
c1r1<-readRDS(paste0(wd.save,"output_S1/result_chain1/chain1_run1.RDS"))
c1r2<-readRDS(paste0(wd.save,"output_S1/result_chain1/chain1_run2.RDS"))
c1r3<-readRDS(paste0(wd.save,"output_S1/result_chain1/chain1_run3.RDS"))
c1r4<-readRDS(paste0(wd.save,"output_S1/result_chain1/chain1_run4.RDS"))
c1r5<-readRDS(paste0(wd.save,"output_S1/result_chain1/chain1_run5.RDS"))

c1r6<-readRDS(paste0(wd.save,"output_S2/result_chain1/chain1_run1.RDS"))
c1r7<-readRDS(paste0(wd.save,"output_S2/result_chain1/chain1_run2.RDS"))
c1r8<-readRDS(paste0(wd.save,"output_S2/result_chain1/chain1_run3.RDS"))
c1r9<-readRDS(paste0(wd.save,"output_S2/result_chain1/chain1_run4.RDS"))
c1r10<-readRDS(paste0(wd.save,"output_S2/result_chain1/chain1_run5.RDS"))
c1r11<-readRDS(paste0(wd.save,"output_S2/result_chain1/chain1_run6.RDS"))

c1r12<-readRDS(paste0(wd.save,"output_S3/result_chain1/chain1_run1.RDS"))
c1r13<-readRDS(paste0(wd.save,"output_S3/result_chain1/chain1_run2.RDS"))
c1r14<-readRDS(paste0(wd.save,"output_S3/result_chain1/chain1_run3.RDS"))
c1r15<-readRDS(paste0(wd.save,"output_S3/result_chain1/chain1_run4.RDS"))
c1r16<-readRDS(paste0(wd.save,"output_S3/result_chain1/chain1_run5.RDS"))



c2r1<-readRDS(paste0(wd.save,"output_S1/result_chain2/chain2_run1.RDS"))
c2r2<-readRDS(paste0(wd.save,"output_S1/result_chain2/chain2_run2.RDS"))
c2r3<-readRDS(paste0(wd.save,"output_S1/result_chain2/chain2_run3.RDS"))
c2r4<-readRDS(paste0(wd.save,"output_S1/result_chain2/chain2_run4.RDS"))
c2r5<-readRDS(paste0(wd.save,"output_S1/result_chain2/chain2_run5.RDS"))
c2r6<-readRDS(paste0(wd.save,"output_S1/result_chain2/chain2_run6.RDS"))

c2r7<-readRDS(paste0(wd.save,"output_S2/result_chain2/chain2_run1.RDS"))
c2r8<-readRDS(paste0(wd.save,"output_S2/result_chain2/chain2_run2.RDS"))
c2r9<-readRDS(paste0(wd.save,"output_S2/result_chain2/chain2_run3.RDS"))
c2r10<-readRDS(paste0(wd.save,"output_S2/result_chain2/chain2_run4.RDS"))
c2r11<-readRDS(paste0(wd.save,"output_S2/result_chain2/chain2_run5.RDS"))

c2r12<-readRDS(paste0(wd.save,"output_S3/result_chain2/chain2_run1.RDS"))
c2r13<-readRDS(paste0(wd.save,"output_S3/result_chain2/chain2_run2.RDS"))
c2r14<-readRDS(paste0(wd.save,"output_S3/result_chain2/chain2_run3.RDS"))
c2r15<-readRDS(paste0(wd.save,"output_S3/result_chain2/chain2_run4.RDS"))
c2r16<-readRDS(paste0(wd.save,"output_S3/result_chain2/chain2_run5.RDS"))

c3r1<-readRDS(paste0(wd.save,"output_S1/result_chain3/chain3_run1.RDS"))
c3r2<-readRDS(paste0(wd.save,"output_S1/result_chain3/chain3_run2.RDS"))
c3r3<-readRDS(paste0(wd.save,"output_S1/result_chain3/chain3_run3.RDS"))
c3r4<-readRDS(paste0(wd.save,"output_S1/result_chain3/chain3_run4.RDS"))
c3r5<-readRDS(paste0(wd.save,"output_S1/result_chain3/chain3_run5.RDS"))

c3r6<-readRDS(paste0(wd.save,"output_S2/result_chain3/chain3_run1.RDS"))
c3r7<-readRDS(paste0(wd.save,"output_S2/result_chain3/chain3_run2.RDS"))
c3r8<-readRDS(paste0(wd.save,"output_S2/result_chain3/chain3_run3.RDS"))
c3r9<-readRDS(paste0(wd.save,"output_S2/result_chain3/chain3_run4.RDS"))
c3r10<-readRDS(paste0(wd.save,"output_S2/result_chain3/chain3_run5.RDS"))

c3r11<-readRDS(paste0(wd.save,"output_S3/result_chain3/chain3_run1.RDS"))
c3r12<-readRDS(paste0(wd.save,"output_S3/result_chain3/chain3_run2.RDS"))
c3r13<-readRDS(paste0(wd.save,"output_S3/result_chain3/chain3_run3.RDS"))
c3r14<-readRDS(paste0(wd.save,"output_S3/result_chain3/chain3_run4.RDS"))
c3r15<-readRDS(paste0(wd.save,"output_S3/result_chain3/chain3_run5.RDS"))


#Bind chain runs together
chain1<-rbind(c1r1,c1r2,c1r3,c1r4,c1r5,c1r6,c1r7,c1r8,c1r9,c1r10,c1r11,c1r12,c1r13,c1r14,c1r15,c1r16)
chain2<-rbind(c2r1,c2r2,c2r3,c2r4,c2r5,c2r6,c2r7,c2r8,c2r9,c2r10,c2r11,c2r12,c2r13,c2r14,c2r15,c1r16)
chain3<-rbind(c3r1,c3r2,c3r3,c3r4,c3r5,c3r6,c3r7,c3r8,c3r9,c3r10,c3r11,c3r12,c3r13,c3r14,c3r15)

#If chains didn't run at the same speed, resize to smallest chain size
dim1<-min(dim(chain1)[1],dim(chain2)[1],dim(chain3)[1])

# Remove columns with no estimations (i.e. t=1 for capture, recovery, and their random time effects)
no_est<-as.numeric(which(c2r1[2,]==0))

burn<-3000

range<-c(burn:dim1)

mcmc_results_burned<-list(chain1=chain1[burn:dim1,-c(no_est)],chain2=chain2[burn:dim1,-c(no_est)],chain3=chain3[burn:dim1,-c(no_est)])

(summ_alldat<-MCMCsummary(mcmc_results_burned, params = c('beta.peakN','phi.J')))


all.data<-readRDS("~/recherche/these_FL/chap5/juvmismatch/data/capt_hist_AY_1990_2019_measures_pheno.RDS")
capt.hist<-all.data$capt.hist.final

pheno<-all.data$N.dat


#### Compute model predictions for phenology effect
mean_pheno<-178.1
sd_pheno<-6.326463

pheno$peakN_scaled<-((pheno$peakN-mean(pheno$peakN))/sd(pheno$peakN))

#Extract posterior distributions for beta peakN and phiJ from model results 
preds_peakN<-MCMCchains(mcmc_results_burned,params = c('beta.peakN','phi.J'))

#Generate range of scaled mismatch values over which to predict survival
range_pN<-seq(from=min(pheno$peakN_scaled), to=max(pheno$peakN_scaled), length.out=100)

#Create dataframe to store results from loop
S.pred.pN<-matrix(nrow=nrow(preds_peakN), ncol=length(range_pN))

#Loop over range of observed peakN values:
for(i in 1:length(range_pN)){
  
  #Apply over all saved samples of phiJ and beta_peakN: plogis(phiJ+beta_peakN*value peakN[i])
  S.pred.pN[,i]<-apply(preds_peakN, MARGIN = 1, FUN=function(x){plogis(x[2]+x[1]*range_pN[i])})
  
}

#Sorting and keeping the 2.5th and 97.5th percentile gives us our BCI for each predicted value 
CI_peakN<-t(apply(S.pred.pN, MARGIN = 2, FUN = function(x){sort(x)[c(round(0.025*length(x)),round(0.5*length(x)),round(0.975*length(x)))]} ))

#Pack all information in a dataframe
effect_peakN<-as.data.frame(cbind(CI_peakN, range_pN))
names(effect_peakN)<-c('LCI','mean','UCI','range_peakN.scaled')

#Compute the simulated effect based on the parameter used and the range of mismatch values fed to model
effect_peakN<-effect_peakN%>%
  mutate(peakN_original=range_peakN.scaled*sd(pheno$peakN)+mean(pheno$peakN))

#Specify the source of the results
effect_peakN$pheno<-'all_data'

#Combine results from reduced analyses and main analysis together
all_results<-rbind(results_combined$effect_peakN,effect_peakN)

#Specify text size parameters for the plot
ax_text_size_f3=15
ax_title_size_f3=20
text_font='Selawik'

#Plot
(plot_peakN_preds<-ggplot(all_results%>%
         mutate(mismatch=case_when(pheno=='early'   ~'12',
                                   pheno=='mid'     ~'8',
                                   pheno=='late'    ~'4',
                                   pheno=='all_data'~'All data'))%>%
         mutate(mismatch=factor(mismatch, levels=c('All data','4','8','12'))),
       aes(x=peakN_original,
           y=mean,fill=(mismatch)))+
  geom_ribbon(aes(ymax=UCI, ymin=LCI), alpha=0.3)+
  geom_line(aes(col=mismatch))+
  scale_x_continuous(name='\nDate of peak plant quality', limits=c(165,195))+
  scale_y_continuous(name='Annual juvenile survival\n', limits = c(0,1))+
    scale_fill_discrete(name='', labels=c('All data','4-8 days','8-12 days','12-16 days'),type = c('#E69F00','#CC79A7','#0072B2','#009E73'))+
    scale_color_discrete(name='', labels=c('All data','4-8 days','8-12 days','12-16 days'),type = c('#E69F00','#CC79A7','#0072B2','#009E73'))+
    scale_linetype_discrete(name='', labels=c('All data','4-8 days','8-12 days','12-16 days'))+
  theme_classic()+
  theme(
    text=element_text(family=text_font),
    legend.text=element_text(family=text_font, size=ax_text_size_f3-3),
    legend.title=element_text(family=text_font, size=ax_text_size_f3),
    legend.position = 'top',
    legend.key.spacing.x = unit(1.2, "cm"),
    legend.justification=c(0.3,0.5),
    plot.tag=element_text(size=ax_text_size_f3),
    axis.text=element_text(size=ax_text_size_f3, colour="black"),
    axis.title=element_text(size=ax_title_size_f3, colour="black", face='bold')))



#Plot betas 
results_combined$summaries

#Extract betas from main analysis
beta_peakN_alldat<-MCMCsummary(mcmc_results_burned, params='beta.peakN')
int_phiJ_alldat<-MCMCsummary(mcmc_results_burned, params='phi.J')

beta_peakN_alldat$pheno<-'all data'
beta_peakN_alldat$parameter<-'beta.peakN'

int_phiJ_alldat$pheno<-'all data'
int_phiJ_alldat$parameter<-'phi.J'

#Bind results of all analyses together
all_betas<-bind_rows(beta_peakN_alldat,int_phiJ_alldat)%>%
  rename(LCI=`2.5%`,UCI=`97.5%`,median=`50%`)%>%
  bind_rows(results_combined$summaries)%>%
  mutate(pheno=factor(pheno, levels=c('late','mid','early','all data'), labels=c('4-8\ndays','8-12\ndays','12-16\ndays','All\ndata')))



#Plots
#Effect of phenology
(plot_beta_peakN<-ggplot(data=all_betas%>%filter(parameter=='beta.peakN'), aes(x=pheno, y=mean, color=pheno))+
  geom_point(size=3)+
  geom_errorbar(aes(ymax=UCI, ymin=LCI), width=0.3)+
    geom_vline(xintercept=3.5, lwd=1, lty=1)+
    scale_color_discrete(name='',type = c('#CC79A7','#0072B2','#009E73','#E69F00'))+
    labs(y=expression(atop(beta[' date of peak plant quality'],"")),
         x='\nData subset (based on mismatch)')+
    theme_classic()+
    theme(
      text=element_text(family=text_font, lineheight = 0.8),
      legend.position='none',
      plot.tag=element_text(size=ax_text_size_f3),
      axis.text=element_text(size=ax_text_size_f3, colour="black"),
      axis.title=element_text(size=ax_title_size_f3, colour="black", face='bold'),
      axis.title.y=element_text(family='Arial', face='bold')))


#Make one figure with predictions + betas for the effect of phenology
beta_peakN_plots<-grid.arrange(plot_peakN_preds,plot_beta_peakN, ncol=2)
#Save it
#ggsave(beta_peakN_plots, file='Submission_GCB/figures/FigS2X_betapeakN.png', width=11, height=6)

#Survival intercepts
(plot_phiJ<-ggplot(data=all_betas%>%filter(parameter=='phi.J'), aes(x=pheno, y=mean, color=pheno))+
    geom_point(size=3)+
    geom_errorbar(aes(ymax=UCI, ymin=LCI), width=0.3)+
    geom_vline(xintercept=3.5, lwd=1, lty=1)+
    scale_color_discrete(name='',type = c('#CC79A7','#0072B2','#009E73','#E69F00'))+
    labs(y='Intercept annual juvenile survival',
         x='Data subset (based on mismatch)')+
    theme_classic()+
    theme(
      text=element_text(family=text_font, lineheight = 0.3),
      legend.position='none',
      plot.tag=element_text(size=ax_text_size_f3*3),
      axis.text=element_text(size=ax_text_size_f3*3, colour="black"),
      axis.title=element_text(size=ax_title_size_f3*3, colour="black", face='bold')))

#Save it
#ggsave(plot_phiJ, file='Submission_GCB/figures/FigS2X_phiJ.png', width=5, height=5)






#   ph_early<-all_results%>%filter(pheno%in%c('early'))
# ph_all<-all_results%>%filter(pheno%in%c('all_data'))
# 
# ggplot(all_results,
#        aes(x=range_peakN.scaled,
#            y=mean,fill=pheno))+
#   #geom_line(aes(y=sim_effect), col='red', lty=2)+
#   geom_ribbon(aes(ymax=UCI, ymin=LCI), alpha=0.3)+
#   geom_line(aes(lty=pheno))+
#   # scale_x_continuous(name='Date of peak plant quality', limits=c(165,195))+
#   # scale_y_continuous(name='Juvenile survival\n', limits = c(0,1))+
#   # geom_point(data=juv_surv_int, aes(x=pN,y=surv.mean,col=factor(year), shape=pheno), size=2)+
#   # geom_errorbar(data=juv_surv_int, aes(x=pN,y=surv.mean, ymin=LCI,ymax=UCI), width=0)+
#   #labs(tag='B')+
#   #geom_smooth(data=check_ms_effect, aes(x=peakN,y=surv.mean), method=lm)+
#   theme_classic()
# 
# 
# 
# ggplot(all_results%>%filter(pheno%!in%'all_data'),
#        aes(x=peakN_original,
#            y=mean,fill=pheno))+
#   geom_line(aes(lty=pheno))+
#   #geom_line(aes(y=sim_effect), col='red', lty=2)+
#   geom_ribbon(aes(ymax=UCI, ymin=LCI), alpha=0.3)+
#    scale_x_continuous(name='Date of peak plant quality', limits=c(165,195))+
#    scale_y_continuous(name='Juvenile survival\n', limits = c(0,1))+
#   scale_fill_discrete(breaks=c('early', 'mid', 'late'),labels=c('Early (mismatch 12-16 days)','Mid (mismatch 8-12 days)','Late (mismatch 4-8 days)'))+
#   scale_linetype_discrete(breaks=c('early', 'mid', 'late'),labels=c('Early (mismatch 12-16 days)','Mid (mismatch 8-12 days)','Late (mismatch 4-8 days)'))+
#   # geom_point(data=juv_surv_int, aes(x=pN,y=surv.mean,col=factor(year), shape=pheno), size=2)+
#   # geom_errorbar(data=juv_surv_int, aes(x=pN,y=surv.mean, ymin=LCI,ymax=UCI), width=0)+
#   labs(fill='Phenology',
#        linetype='Phenology')+
#   #geom_smooth(data=check_ms_effect, aes(x=peakN,y=surv.mean), method=lm)+
#   theme_classic()
# 
# 
# 
# #Fig comparison parameters (phiJ and beta_peakN)
# results_combined$summaries
# colnames(summ_alldat)<-colnames(results_combined$summaries)[1:7]
# rownames(summ_alldat)<-NULL
# summ_alldat$pheno<-'all_data'
# summ_alldat$parameter<-c('beta.peakN','phi.J')
# summaries<-rbind(results_combined$summaries,summ_alldat)
# 
# (fig_pheno_beta_phiJ<-ggplot(data=summaries%>%filter(parameter=='phi.J'), aes(x=factor(pheno, levels=c('early','mid','late','all_data')),y=mean))+
#     geom_point(size=3)+
#     geom_errorbar(aes(ymin=LCI,ymax=UCI), width=0.125)+
#     #scale_x_discrete(name='Data selected in analysis', labels=c('high mismatch\n(12-16 days)','medium mismatch\n(8-12 days)','low mismatch\n(4-8 days)','all data'))+
#     scale_x_discrete(name=NULL, labels=NULL)+
#     scale_y_continuous(name='Intercept juvenile survival\n(phi.J)', breaks=c(-2.5,-1.5,-0.5,0.5))+
#     labs(tag='A')+
#     geom_vline(xintercept=3.5, lty=2)+
#     theme_classic()+
#     theme(axis.text = element_text(size=12),
#           axis.title = element_text(size=16)))
# 
# (fig_pheno_beta_peakN<-ggplot(data=summaries%>%filter(parameter=='beta.peakN'), aes(x=factor(pheno, levels=c('early','mid','late','all_data')),y=mean))+
#     geom_point(size=3)+
#     geom_errorbar(aes(ymin=LCI,ymax=UCI), width=0.125)+
#     scale_x_discrete(name='\nData selected in analysis', labels=c('Strong mismatch\n(12-16 days)\nn = 7 557','Intermediate mismatch\n(8-12 days)\nn = 5 776','Weak mismatch\n(4-8 days)\nn = 5 878','All data\nn = 29 026'))+
#     scale_y_continuous(name='Effect of phenology\n(beta_NDVI50)')+
#     labs(tag='B')+
#     geom_vline(xintercept=3.5, lty=2)+
#     theme_classic()+
#     theme(axis.text = element_text(size=12),
#           axis.title = element_text(size=16)))
# 
# 
# 
# gridExtra::grid.arrange(fig_pheno_beta_phiJ, fig_pheno_beta_peakN, nrow=2)
# 
# 


