rm(list=ls())
library(ggplot2)
library(tidyverse)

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


#Put in a list for MCMCvis package
mcmc_out<-list(chain1=chain1[1:dim1,-c(no_est)],chain2=chain2[1:dim1,-c(no_est)],chain3=chain3[1:dim1,-c(no_est)])



# #Read the data if necessary
# sim.data<-readRDS(paste0(wd.save,"data_sim_ms_and_sex.RDS"))
# T.recap.H<-sim.data$T.recap.H             #True recapture high
# T.recap.L<-sim.data$T.recap.L             #True recapture low
# actual.survival<-sim.data$sim.survival    #True survival
# T.emigr.jf<-sim.data$T.emigr.jf           #True emigration probability young females
# T.emigr.jm<-sim.data$T.emigrjm           #True emigration probability young males
# T.p.high<-sim.data$T.p.high               #True Probability of juveniles transitioning to high capture group               
# T.p.low<-sim.data$T.p.low                 #True Probability of juveniles transitioning to low capture group    
# T.paH<-sim.data$T.piaH                    #True Probability of adults being in the high capture group
# T.recov.all<-sim.data$T.recov.all         #True Recovery probabilities
# T.paEm<-sim.data$T.paEm                   #True emigration probability - males
# T.paEf<-sim.data$T.paEf                   #True emigration probability - females
# df_sim_juvs<-sim.data$df_sim_juvs         # Simulated mismatch and feather length data
# period1<-sim.data$period1                 # Index for period 1
# period2<-sim.data$period2[1:13]           # Index for period 2
# sim_juvs<-sim.data$df_sim_juvs     
# s_ms<-sim.data$mismatch                   #Mismatch values
# 
# ###Input parameters for the simulation
# library(lme4)
# lm_gr<-lmer(data=df_sim_juvs, age.at.B~scale(prim9.B)+(1|an_B))
# lm_gr_sum<-summary(lm_gr)
# 
# s_int.age<-lm_gr_sum$coefficients[1,1]      # Age model intercept feather 
# s_beta.prim9<-lm_gr_sum$coefficients[2,1]   # Age model beta feather
# s_sd.prim<-lm_gr_sum$sigma                  # Age model residual variance
# s_sd.yr.prim<-sqrt(var(ranef(lm_gr)$an_B))  # Age model random year effect variance
# phiA<-2                                     # true Phi adults, 
# sigma.phiA<-0.25                            # etc... the rest is intuitive
# phiJ<-0
# sigma.phiJ<-0.35
# int.r<-qlogis(0.3)
# sigma.r<-0.4
# int.p<-qlogis(0.1)
# sigma.p<-0.4
# 
# 
# s_Sa.mean.p1<-mean(actual.survival[period1,3])
# s_Sa.mean.p2<-mean(actual.survival[period2,3])
# 
# s_Sj.mean.p1<-mean(actual.survival[period1,2])
# s_Sj.mean.p2<-mean(actual.survival[period2,2])
# 
# s_beta.p.low<--1
# s_beta.p.f<-0
# hunt.effect.ad<- -0.62
# hunt.effect.juv<- -0.3
# s_beta.ms<- -0.045
# 
# 
# s_paH<-rep(mean(T.paH), times=2) # proportion of adults in high observability group
# s_paE<-c(mean(T.paEm),0) # proportion of adults in high observability group
# 
# #Transitions of juveniles to adults with high/lo/no capturability
# s_pjH<-c(0.01,0.1) # proportion of surviving young that are in the high recapture group as adults
# s_pjE<-c(0.9,0.1) # proportion of surviving young to emigrate
# s_pjL <-1-s_pjH-s_pjE #Proportion of surviving young to transition to 'low'
# 
# #Pack these values to put into traceplot function
# packed.gvalues.age<-c(s_int.age,s_beta.prim9,s_sd.prim,s_sd.yr.prim)
# 
# packed.gvalues.surv<-c(phiA,sigma.phiA,
#                       phiJ,sigma.phiJ,
#                       int.r,sigma.r,
#                       int.p,sigma.p,
#                       s_beta.p.low,s_beta.p.f,s_beta.ms,hunt.effect.ad,hunt.effect.juv,
#                       s_paH,s_paE,s_pjH,s_pjE,s_pjL,
#                       s_Sa.mean.p1,s_Sa.mean.p2,s_Sj.mean.p1,s_Sj.mean.p2)

#each sample burned removes 3 iterations
library(MCMCvis)
burn<-1
burn<-3000


MCMCtrace(mcmc_out,params = c('int_age','beta_prim9','sd.prim','sd.year.prim'),
          pdf=F,iter = (dim1-burn))

MCMCtrace(mcmc_out,params = c("int.r.ad", 'sigma.r.ad', 
                              "int.r.juv", 'sigma.r.juv', 
                              'int.p', 'sigma.p', 
                              "phi.A", 'sigma.phiA',
                              "phi.J", 'sigma.phiJ', 
                              "beta.peakN",'beta.p.f',"beta.ms",'beta.hunt.ad','beta.hunt.juv','beta.p.L',
                              'paH','pjH', 'pjL',
                              'paE','pjE', 
                              'Sa.mean.p1', 'Sa.mean.p2','Sa.mean.p3', 'Sj.mean.p1', 'Sj.mean.p2','Sj.mean.p3'),
          pdf=F,iter = (dim1-burn))


#Range of iterations to keep for visualizing results
#burn<-3000

range<-c(burn:dim1)

mcmc_results_burned<-list(chain1=chain1[burn:dim1,-c(no_est)],chain2=chain2[burn:dim1,-c(no_est)],chain3=chain3[burn:dim1,-c(no_est)])



MCMCsummary(mcmc_results_burned, params=c('paH'))

MCMCsummary(mcmc_results_burned,params = c("int.r.ad", 'sigma.r.ad', 
                              "int.r.juv", 'sigma.r.juv', 
                              'int.p', 'sigma.p', 
                              "phi.A", 'sigma.phiA',
                              "phi.J", 'sigma.phiJ', 
                              "beta.peakN",'beta.p.f',"beta.ms",'beta.hunt.ad','beta.hunt.juv','beta.p.L',
                              'paH','pjH', 'pjL',
                              'paE','pjE', 
                              'Sa.mean.p1', 'Sa.mean.p2','Sa.mean.p3', 'Sj.mean.p1', 'Sj.mean.p2','Sj.mean.p3'))


MCMCsummary(mcmc_results_burned, params='beta.p.L')
MCMCsummary(mcmc_results_burned, params='beta.p.f')
MCMCtrace(mcmc_results_burned, params='beta.p.L', pdf=F)
MCMCtrace(mcmc_results_burned, params='beta.p.f', pdf=F, iter=dim1-burn)

#Graphs

# Recapture high P
#summarize results from MCMC
(summary.recap.H<-MCMCsummary(mcmc_results_burned, params=c('p.high.m','p.high.f')))

#Create data frame with results and true input values
comp.recap.H<-data.frame(time=rep(1:(nrow(summary.recap.H)/2), times=2),mean.est=summary.recap.H$mean,lci.est=summary.recap.H$"2.5%",uci.est=summary.recap.H$"97.5%", sex=rep(c('males','females'), each=(nrow(summary.recap.H)/2)),capt.gr=rep('high', times=nrow(summary.recap.H)))

#Plot both (red is input)
ggplot(data=comp.recap.H,
       aes(y=mean.est,
           x=time,
           col=sex))+
  geom_point()+
  geom_line()+
  geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)+
  #geom_point(aes(y=sim), col='black')+
  #geom_line(aes(y=sim), col='black')+
  ggtitle(label='recaptures - high')


# Recapture low P
(summary.recap.L<-MCMCsummary(mcmc_results_burned, params=c('p.low.m','p.low.f')))

#Create data frame with results and true input values
comp.recap.L<-data.frame(time=rep(1:(nrow(summary.recap.L)/2), times=2),mean.est=summary.recap.L$mean,lci.est=summary.recap.L$"2.5%",uci.est=summary.recap.L$"97.5%", sex=rep(c('males','females'), each=(nrow(summary.recap.L)/2)),capt.gr=rep('low', times=nrow(summary.recap.L)))

ggplot(data=comp.recap.L,
       aes(y=mean.est,
           x=time,
           col=sex))+
  geom_point()+
  geom_line()+
  geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)+
  #geom_point(aes(y=sim), col='black')+
  #geom_line(aes(y=sim), col='black')+
  ggtitle(label='recaptures - low')

comp.recap<-rbind(comp.recap.H,comp.recap.L)


# comp.recap%>%filter(par%in%c('p.high.f','p.high.m'))
# 
# 
# highm<-comp.recap%>%filter(par%in%c('p.high.m'))
# highf<-comp.recap%>%filter(par%in%c('p.high.f'))
# 
# lowm<-comp.recap%>%filter(par%in%c('p.low.m'))
# lowf<-comp.recap%>%filter(par%in%c('p.low.f'))
# 
# 
# mean(highf[,2]/highm[,2])
# mean(lowf[,2]/lowm[,2])
# 
# mean(highm[,2]/lowm[,2])
# mean(highf[,2]/lowf[,2])



(LE_prob<-ggplot(data=comp.recap,
       aes(y=mean.est,
           x=time+1990,
           col=sex,
           shape=capt.gr))+
  geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)+
  geom_point(size=2)+
  geom_line()+
  scale_color_discrete(type=c('#94bcaa','#568F8B'),name='Capturability\nGroup', labels=c('females high','males high','females low', 'males low'))+
  scale_y_continuous(name='Live encounter probability')+
  scale_x_continuous(name='Year',breaks = seq(from=1990, to=2020, by=5))+
  theme_classic()+
  theme(legend.position = 'none'))

#ggsave(LE_prob,file='~/Doc/MSs/MS_mismatch_juveniles/MS/figures/live encounter probabilities.JPG', width=6, height=6)

#Recoveries
(summary.recov<-MCMCsummary(mcmc_results_burned, params=c('r.ad','r.juv')))

comp.recov<-data.frame(time=rep(2:((nrow(summary.recov)+2)/2), times=2),par=rep(c('ad','juv'), each=nrow(summary.recov)/2),mean.est=summary.recov$mean,lci.est=summary.recov$"2.5%",uci.est=summary.recov$"97.5%")



df.comp<-data.frame(time=2:30, mean.est.ad=comp.recov$mean.est[1:29], mean.est.juv=comp.recov$mean.est[30:58])

df.comp%>%
  mutate(prop=mean.est.ad/mean.est.juv)%>%
  pull(prop)%>%
  mean()


df.comp%>%
  pull(mean.est.ad)%>%
  sd()->vad

df.comp%>%
  pull(mean.est.juv)%>%
  sd()->vjv

vjv/vad

(recov<-ggplot(data=comp.recov,
       aes(y=mean.est,
           x=time+1989, col=par))+
  geom_point(size=2)+
  geom_line()+
  geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)+
  scale_y_continuous(limits=c(0,0.4), name='Recovery probability')+
  scale_x_continuous(name='Year',breaks = seq(from=1990, to=2020, by=5))+
  scale_color_discrete(type=c('#F28E2B','#4E79A7'))+
  theme_classic()+
  theme(legend.position='none'))
  #geom_point(aes(y=sim), col='red')+
  #geom_line(aes(y=sim), col='red')+

#ggsave(recov,file='~/Doc/MSs/MS_mismatch_juveniles/MS/figures/recovery probabilities.JPG', width=6, height=6)


# MODEL<-"m28_H"
# 
# 
# recovs_col_effect<-read_csv2('~/Doc/Survival_analysis/analyse_effet_collier/survival_only/results_locked_heterogeneity/resultats_R/m28_H.csv', col_types = 'ciiiiiidddd')%>%
#   dplyr::rename(LCI='CI-', UCI='CI+')%>%
#   mutate(Time=Time+1989)%>%
#   filter(Parameters %in% c('E'))%>%
#   mutate(State=ifelse( To==2,'Recap',ifelse( To==3,'Resight',ifelse(From==5,'rec.band', ifelse(From==6,'rec.col', 'ERROR')))))%>% 
#   filter(To==4,From %in% c(5))%>%
#   dplyr::select(time=Time,Estimates,LCI,UCI)
# 
# 
# 
# compare_with_col<-comp.recov%>%
#   filter(par=='ad')%>%
#   mutate(time=time+1989)%>%
#   left_join(recovs_col_effect, by='time')
# 
# 
# 
# ggplot(data=compare_with_col,
#        aes(y=mean.est,
#            x=time))+
#   geom_point()+
#   geom_line()+
#   geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)+
#   
#   geom_point(aes(y=Estimates), col='blue')+
#   geom_line(aes(y=Estimates), col='blue')+
#   geom_errorbar(aes(ymax=UCI,ymin=LCI), col='blue', width=0.5)+
#   scale_y_continuous(limits=c(0,1))+
#   #geom_point(aes(y=sim), col='red')+
#   #geom_line(aes(y=sim), col='red')+
#   ggtitle(label='recoveries')
# 


MCMCtrace(mcmc_results_burned, params=c('phi.A','sigma.phiA','phi.J','sigma.phiJ'), iter=dim1-burn, pdf=F)
#Survie adulte ####
(summary.survie<-MCMCsummary(mcmc_results_burned, params=c('Sa','Sj.t')))
summary.survie<-bind_rows(summary.survie[1:29,],summary.survie[30,],summary.survie[30:57,])
summary.survie[30,]<-NA

comp.survival<-data.frame(parameter=rep(c('adultes','jeunes'), each=nrow(summary.survie)/2),
                          time=rep(1:(nrow(summary.survie)/2),times=2),
                          #sim=c(actual.survival$'Survie adultes',actual.survival$'Survie jeunes'),
                          mean.est=summary.survie$mean,
                          lci.est=summary.survie$"2.5%",
                          uci.est=summary.survie$"97.5%")

comp.survival%>%filter(parameter=='jeunes')%>%pull(mean.est)%>%sd(na.rm=T)
comp.survival%>%filter(parameter=='adultes')%>%pull(mean.est)%>%sd(na.rm=T)

#Graph adult survival
ggplot(data=comp.survival%>%filter(parameter=='adultes'),
       aes(y=mean.est,
           x=time))+
  geom_point()+
  geom_line()+
  geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)
  #geom_point(aes(y=sim), col='red')+
  #geom_line(aes(y=sim), col='red')

#Graph juvenile survival
ggplot()+
  geom_point(data=comp.survival%>%
               mutate(year=time+1989)%>%
               filter(parameter=='jeunes'),
             aes(y=mean.est,
                 x=time+1989))+
  geom_line(data=comp.survival%>%
              mutate(year=time+1989)%>%
              filter(parameter=='jeunes'),
            aes(y=mean.est,
                x=time+1989))+
  
  geom_errorbar(data=comp.survival%>%
                  mutate(year=time+1989)%>%
                  filter(parameter=='jeunes'),aes(y=mean.est,
                                                  x=time+1989,ymax=uci.est,ymin=lci.est), width=0.5)+
  geom_point(data=mean.sim%>%filter(Time<2018),aes(x=Time, y=Estimates))+
  geom_line(data=mean.sim%>%filter(Time<2018),aes(x=Time, y=Estimates))+
  geom_errorbar(data=mean.sim%>%filter(Time<2018),aes(x=Time, ymin=LCI, ymax=UCI), width=0.3)


mean.sim%>%filter(Time<2018)%>%pull(Estimates)%>%sd()
comp.survival%>%mutate(year=time+1989)%>%filter(parameter=='jeunes')%>%pull(mean.est)%>%sd(na.rm=T)

ggplot(data=comp.survival%>%
         mutate(year=time+1989)%>%
         filter(parameter=='jeunes',
                year<2002),
       aes(y=mean.est,
           x=time+1989))+
  geom_point()+
  geom_line()+
  geom_point(data=comp.survival2%>%
               mutate(year=time+1989)%>%
               filter(parameter=='jeunes',
                      year<2002),
             aes(y=mean.est,
                 x=time+1989), col='green')+
  geom_line(data=comp.survival2%>%
              mutate(year=time+1989)%>%
              filter(parameter=='jeunes',
                     year<2002),
            aes(y=mean.est,
                x=time+1989), col='green')+
  geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)+
geom_errorbar(data=comp.survival2%>%
                mutate(year=time+1989)%>%
                filter(parameter=='jeunes',
                       year<2002),aes(ymax=uci.est,ymin=lci.est), width=0.5, col='green')

  #geom_point(aes(y=sim), col='red')+
  #geom_line(aes(y=sim), col='red')
MCMCtrace(mcmc_results_burned, params=c('phi.A', 'sigma.phiA'), pdf=F, iter=dim1-burn)
MCMCsummary(mcmc_results_burned, params=c('phi.A', 'sigma.phiA'))
(survival_all<-ggplot(data=comp.survival,
       aes(y=mean.est,
           x=time+1989,
           col=parameter))+
    geom_vline(xintercept = 1997.5, lty=2)+
    geom_vline(xintercept = 2007.5, lty=2)+
  annotate(geom = 'text', x=1993, y=0.65, label = 'Historical hunting\nregulations' )+
  annotate(geom = 'text', x=2002.5, y=0.65, label = 'Special hunting\nregulations in\nCanada only' )+
  annotate(geom = 'text', x=2013.25, y=0.65, label = 'Special hunting\nregulations in\nCanada and the USA' )+
  
  geom_point(size=2)+
  geom_line()+
  scale_color_discrete(type=c('#F28E2B','#4E79A7'))+
  scale_y_continuous(name='Annual survival probability \n')+
  scale_x_continuous(name='\n Year',breaks = seq(from=1990, to=2020, by=5))+
  geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)+
  theme_classic()+
  theme(legend.position='none',
        axis.text = element_text(size=10),
        axis.title = element_text(size=12)))#+
 
ggsave(survival_all,file='~/Doc/MSs/MS_mismatch_juveniles/MS/figures/survival.pdf', width=6, height=6)

mms<-mean(check_ms_effect$mean_ms_wbtg, na.rm=T)
sdms<-sd(check_ms_effect$mean_ms_wbtg, na.rm=T)

# CH.TRUE<-sim.data$CH.TRUE
# CH<-sim.data$CH
# sex<-sim.data$sex
# males<-which(sex==1)
# females<-which(sex==2)
# alive.states<-c(2,3,4)
# newly.dead.states<-c(5)
# 
# get.z.y<-function(x) x[min(which(x!=0))]
# IS<-apply(CH.TRUE,1,get.z.y) #Get the first state individuals are in
# 
# #Get ages of individuals
# age<-IS
# age[age>1]<-2 #individuals in initial state 2 or 3 are adults, coded as age=2, no need for 4 as no initially marked in state 4
# 
# #Get lineID of juveniles
# juv <- which(age==1)
# ad  <- which(age==2)
# 
# # Compute time of first capture
# get.first <- function(x) min(which(x!=0))
# f <- apply(CH, 1, get.first)
# 
# 
# T.recap.H<-rep(NA, times=n.occasions)
# T.recap.L<-rep(NA, times=n.occasions)
# 
# #Probabilité de reprise
# T.recov.all<-rep(NA, times=n.occasions)
# T.recov.j<-rep(NA, times=n.occasions)
# T.recov.ad<-rep(NA, times=n.occasions)
# T.emigr.jm<-rep(NA, times=n.occasions)
# T.emigr.jf<-rep(NA, times=n.occasions)
# T.pjH.m<-rep(NA, times=n.occasions)
# T.pjH.f<-rep(NA, times=n.occasions)
# T.piaH<-rep(NA, times=n.occasions)
# T.piaL<-rep(NA, times=n.occasions)
# T.paEm<-rep(NA, times=n.occasions)
# T.paEf<-rep(NA, times=n.occasions)
# #dead.ring.first<-rep(NA, times=n.occasions+1)
# #dead.col.first<-rep(NA, times=n.occasions+1)




####################################################
# for (t in 2:(n.occasions)){
#   
#   
#   
#   
#   #dead.ring.first[t]<-length(which(DTH[,t]==33))/(bpy+cpy)
#   #dead.col.first[t]<-length(which(DTH[,t]==44))/(bpy+cpy)
#   
#   id_remove_t<-which(is.na(CH.TRUE[,t-1])) #Remove individuals that are marked at t or after
#   
#   #Separate data in males/females for some analyses
#   CHTm<-CH.TRUE[males,]
#   CHTf<-CH.TRUE[females,]
#   
#   #Prob de recapture low
#   id_L_t<-which(CH.TRUE[,t]==3)                          #Who was alive in state 3 at t
#   id_L_t_recap<-id_L_t[which(id_L_t %!in%id_remove_t)]   #Remove those that were just captured at t
#   alive_t_L<-length(id_L_t_recap)                        #number of birds alive in state 2 captured before t
#   capt_t_L<-length(which(CH[id_L_t_recap,t]==1))         #number of birds alive in state 2 that were observed
#   T.recap.L[t]<-capt_t_L/alive_t_L                       #Compute the proportion observed
#   
#   #p.recap high
#   id_H_t<-which(CH.TRUE[,t]==2)                          #Who was alive in state 2 at t
#   id_H_t_recap<-id_H_t[which(id_H_t %!in%id_remove_t)]   #Remove those that were just captured at t
#   alive_t_H<-length(id_H_t_recap)                        #number of birds alive in state 3 captured before t
#   capt_t_H<-length(which(CH[id_H_t_recap,t]==1))         #number of birds alive in state 2 that were observed
#   T.recap.H[t]<-capt_t_H/alive_t_H                       #Compute proportion
#   
#   #Prop young emigrating
#   #males
#   young_t_m1<-which(CHTm[,t-1]==1)                    #Who was young (and marked) at t-1
#   id_E_t<-which(CHTm[,t]==4)                          #Who was alive in state 4 at t (emigrated)
#   id_E_t_step<-id_E_t[which(id_E_t %in%young_t_m1)]      #only consider those that were marked at t-1
#   emigr_t<-length(id_E_t_step)                           #number of birds alive in state 4 initially marked at t-1
#   id_alive_j_t<-which(CHTm[young_t_m1,t]%in%c(alive.states)) #Who was marked at t-1 as young and is still alive at t
#   alive_j_t<-length(id_alive_j_t)                        #number of birds alive that were juv at previous timestep
#   T.emigr.jm[t]<-emigr_t/alive_j_t                          #Compute proportion
#   
#   #females
#   young_t_m1<-which(CHTf[,t-1]==1)                    #Who was young (and marked) at t-1
#   id_E_t<-which(CHTf[,t]==4)                          #Who was alive in state 4 at t (emigrated)
#   id_E_t_step<-id_E_t[which(id_E_t %in%young_t_m1)]      #only consider those that were marked at t-1
#   emigr_t<-length(id_E_t_step)                           #number of birds alive in state 4 initially marked at t-1
#   id_alive_j_t<-which(CHTf[young_t_m1,t]%in%c(alive.states)) #Who was marked at t-1 as young and is still alive at t
#   alive_j_t<-length(id_alive_j_t)                        #number of birds alive that were juv at previous timestep
#   T.emigr.jf[t]<-emigr_t/alive_j_t                          #Compute proportion
#   
#   
#   #Prop young males high p
#   young_t_m1<-which(CHTm[,t-1]==1)                    #Who was young (and marked) at t-1
#   id_H_t<-which(CHTm[,t]==2)                          #Who was alive in state 2 at t (p.high)
#   id_H_t_step<-id_H_t[which(id_H_t %in%young_t_m1)]      #only consider those that were marked at t-1
#   phigh_t<-length(id_H_t_step)                           #number of birds alive in state 2 initially marked at t-1
#   id_alive_j_t<-which(CHTm[young_t_m1,t]%in%c(alive.states)) #Who was marked at t-1 as young and is still alive at t
#   alive_j_t<-length(id_alive_j_t)                        #number of birds alive that were juv at previous timestep
#   T.pjH.m[t]<-phigh_t/alive_j_t                          #Compute proportion
#   
#   #Prop young females high p
#   young_t_m1<-which(CHTf[,t-1]==1)                    #Who was young (and marked) at t-1
#   id_H_t<-which(CHTf[,t]==2)                          #Who was alive in state 2 at t (p.high)
#   id_H_t_step<-id_H_t[which(id_H_t %in%young_t_m1)]      #only consider those that were marked at t-1
#   phigh_t<-length(id_H_t_step)                           #number of birds alive in state 2 initially marked at t-1
#   id_alive_j_t<-which(CHTf[young_t_m1,t]%in%c(alive.states)) #Who was marked at t-1 as young and is still alive at t
#   alive_j_t<-length(id_alive_j_t)                        #number of birds alive that were juv at previous timestep
#   T.pjH.f[t]<-phigh_t/alive_j_t                          #Compute proportion
#   
#   # #Prop young low p
#   # young_t_m1<-which(CH.TRUE[,t-1]==1)                    #Who was young (and marked) at t-1
#   # id_L_t<-which(CH.TRUE[,t]==3)                          #Who was alive in state 2 at t (p.high)
#   # id_L_t_step<-id_L_t[which(id_L_t %in%young_t_m1)]      #only consider those that were marked at t-1
#   # plow_t<-length(id_L_t_step)                           #number of birds alive in state 2 initially marked at t-1
#   # id_alive_j_t<-which(CH.TRUE[young_t_m1,t]%in%c(alive.states)) #Who was marked at t-1 as young and is still alive at t
#   # alive_j_t<-length(id_alive_j_t)                        #number of birds alive that were juv at previous timestep
#   # T.p.low[t]<-plow_t/alive_j_t                          #Compute proportion
#   
#   #Prob adult high/low p
#   marked_tm1<-which(f==t-1)
#   ad_marked_tm1<-marked_tm1[which(marked_tm1 %in%ad)]
#   T.piaH[t]<-length(which(CH.TRUE[ad_marked_tm1,t-1]==2))/length(ad_marked_tm1)
#   T.piaL[t]<-length(which(CH.TRUE[ad_marked_tm1,t-1]==3))/length(ad_marked_tm1)
#   
#   
#   #Prob adult emigration
#   ad.m_B_tm1<-which(CHTm[,t-1] %in% c(2,3))    #Adults alive at t-1 in states 2 or 3
#   T.paEm[t]<-length(which(CHTm[ad.m_B_tm1,t]==4))/length(ad.m_B_tm1)
#   
#   ad.f_B_tm1<-which(CHTf[,t-1] %in% c(2,3))    #Adults alive at t-1 in states 2 or 3
#   T.paEf[t]<-length(which(CHTf[ad.f_B_tm1,t]==4))/length(ad.f_B_tm1)
#   
#   #Prob de recovery
#   #Nombre de reprises
#   # deadj_t<-length(which(CH.TRUE[j_id_t,t] ==3)) #All marked as young in state 2 at t are alive at t
#   # recj_t<-length(which(CH[j_id_t,t]==2))        #All marked as young observed as 1 at t are captured at t
#   # T.recov.j[t]<-recj_t/deadj_t                 #Compute the proportion captured
#   # 
#   # deadad_t<-length(which(CH.TRUE[ad_id_t,t] ==3)) #All marked as young in state 2 at t are alive at t
#   # recad_t<-length(which(CH[ad_id_t,t]==2))        #All marked as young observed as 1 at t are captured at t
#   # T.recov.ad[t]<-recad_t/deadad_t                 #Compute the proportion captured
#   
#   #For now all birds are recovered with the same probability
#   
#   dead.all<-length(which(CH.TRUE[,t]==newly.dead.states))
#   rec.all<-length(which(CH[,t]==2))
#   T.recov.all[t]<-rec.all/dead.all
# }
# 
# T.recap.H<-T.recap.H[-1]
# T.recap.L<-T.recap.L[-1]
# T.emigr.jf<-T.emigr.jf[-1]
# T.emigr.jm<-T.emigr.jm[-1]
# T.pjH.m<-T.pjH.m[-1]
# T.pjH.f<-T.pjH.f[-1]
# T.piaH<-T.piaH[-1]
# T.recov.all<-T.recov.all[-1]
# T.paEm<-T.paEm[-1]
# T.paEf<-T.paEf[-1]



# Heterogeneity parameters
(summary.hetero<-MCMCsummary(mcmc_results_burned, params=c('pjE','pjH','pjL',
                                                           'paH','paE')))
n.occasions<-nrow(summary.survie)/2
comp.hetero<-data.frame(parameter=rep(c('pjEm','pjEf','pjHm','pjHf','pjLm','pjLf',
                                       'paHm','paHf','paEm','paEf'), each=n.occasions-1),
                        categ=rep(c('Emigration','Emigration','Observability','Observability','Observability','Observability','Observability','Observability','Emigration','Emigration'), each=n.occasions-1),
                        # sim=c(T.emigr.jm,T.emigr.jf,
                        #       T.pjH.m,T.pjH.f,
                        #       T.paH,T.paH, T.paEm,T.paEf),
                        # mean.sim=rep(c(mean(T.emigr.jm),mean(T.emigr.jf),
                        #                mean(T.pjH.m),mean(T.pjH.f),
                        #                mean(T.paH),mean(T.paH), mean(T.paEm),mean(T.paEf)), each=n.occasions-1),
                        # sd.sim=rep(c(sd(T.emigr.jm),sd(T.emigr.jf),
                        #              sd(T.pjH.m),sd(T.pjH.f),
                        #              sd(T.paH),sd(T.paH), sd(T.paEm),sd(T.paEf)), each=n.occasions-1),
                        mean.est=rep(summary.hetero$mean, each=n.occasions-1),
                        lci.est=rep(summary.hetero$"2.5%",each=n.occasions-1),
                        uci.est=rep(summary.hetero$"97.5%", each=n.occasions-1))


(summary.hetero<-MCMCsummary(mcmc_results_burned, params=c('pjE','pjH','pjL',
                                                           'paH','paE')))
names(summary.hetero)<-c('mean','se','LCI','med','UCI','Rhat','n.eff','parameter')
summary.hetero$parameter<-c('Emigration juvenile males',
                            'Emigration juvenile females',
                            'Observability high juvenile males',
                            'Observability high juvenile female',
                            'Observability low juvenile male',
                            'Observability low juvenile female',
                            'Observability high adult male',
                            'Observability high adult female',
                            'Emigration adult males',
                            'Emigration adule females')



emigr<-ggplot(data=summary.hetero%>%filter(str_detect(parameter,pattern='Emigr')),
       aes(y=mean,
           x=parameter))+
  geom_point()+
  geom_errorbar(aes(ymax=UCI,ymin=LCI), width=0.1)+
  scale_x_discrete(name='', labels=c('Adult females','Adult males',
                                                      'Juvenile females','Juvenile males'))+
  # #geom_jitter(aes(y=sim), col='red', width=0.1, pch=4, alpha=0.3)+
  #geom_point(aes(x=parameter, y=mean.sim), col='red',size=2)+
  #geom_errorbar(aes(ymax=mean.sim+1.96*sd.sim, ymin=mean.sim-1.96*sd.sim), width=0.1, col='red')+
  scale_y_continuous(name='Probability of emigration',lim=c(0,1))+
  theme_classic()
ggsave(emigr, file='~/Doc/MSs/MS_mismatch_juveniles/MS/figures/emigration.pdf', width=6, height=6)


obs.gr<-ggplot(data=summary.hetero%>%filter(str_detect(parameter,pattern='Obs'),
                                    str_detect(parameter,pattern='high')),
       aes(y=mean,
           x=parameter))+
  geom_point()+
  geom_errorbar(aes(ymax=UCI,ymin=LCI), width=0.1)+
  scale_x_discrete(name='', labels=c('Adult females','Adult males',
                                     'Juvenile females','Juvenile males'))+
  # # #geom_jitter(aes(y=sim), col='red', width=0.1, pch=4, alpha=0.3)+
  #geom_point(aes(x=parameter, y=mean.sim), col='red',size=2)+
  #geom_errorbar(aes(ymax=mean.sim+1.96*sd.sim, ymin=mean.sim-1.96*sd.sim), width=0.1, col='red')+
  scale_y_continuous(name='Probability of being in high encounter group',lim=c(0,1))+
  theme_classic()



fig.het<-gridExtra::grid.arrange(emigr, obs.gr, nrow=2)

ggsave(fig.het, file='~/Doc/MSs/MS_mismatch_juveniles/MS/figures/het.pdf', width=6, height=6)


MCMCtrace(mcmc_results_burned, params=c('pjE','pjH','pjL',
                                          'paH','beta.p.f','beta.p.L','paE'), pdf=F)
#Make sure probabilities add up to 1
sum(summary.hetero$mean[c(1,3,5)]) #Juvenile males
sum(summary.hetero$mean[c(2,4,6)]) #Juvenile females

#Not for adults as prob of being in high observability group is complement of being in low observability group
#Adults can only emigrate as a transition and not an initial state.
n.occasions=29
all.data<-readRDS("~/recherche/these_FL/chap5/juvmismatch/data/capt_hist_AY_1990_2019_measures_pheno.RDS")
capt.hist<-all.data$capt.hist.final


capt.hist%>%
  filter(ageB=='ad')%>%nrow()

capt.hist%>%
  filter(ageB=='juv')->allo
length(which(is.na(allo$mismatch)==F))

mismatch<-capt.hist%>%
  filter(!is.na(mismatch))%>%
  pull(mismatch)
mean_mismatch<-capt.hist%>%
  mutate(time=year-1989)%>%
  group_by(time,year)%>%
  dplyr::summarize(mean_ms_wbtg=mean(mismatch, na.rm=T),sd_ms_wbtg=sd(mismatch,na.rm=T))

all.data$N.dat$mismatch.wbtg<-mean_mismatch$mean_ms_wbtg

pheno<-all.data$N.dat
#Predictions mismatch effect
(summary.pred.ms<-MCMCsummary(mcmc_results_burned, params=c('S.pred.ms')))
(summary.mean.ms<-MCMCsummary(mcmc_results_burned, params=c('mean_ms_all')))
sd_ms<-MCMCsummary(mcmc_results_burned, param='sd_mean_ms_all')

summary.mean.ms$time<-2:n.occasions
summary.mean.ms$sd_ms<-sd_ms$mean
comp.ms<-summary.mean.ms%>%
  mutate(mean=mean+-35-1,
         lci=`2.5%`+-35-1,
         uci=`97.5%`+-35-1,
         time=2:n.occasions)%>%
  mutate(LCI_ms=mean-1.96*sd_ms,
         UCI_ms=mean+1.96*sd_ms)%>%
  dplyr::select(ms.mean.est=mean,ms.mn.lci=LCI_ms,ms.mn.uci=UCI_ms,time)

(MCMCsummary(mcmc_results_burned, params=c('beta.ms')))
(MCMCsummary(mcmc_results_burned, params=c('beta.hunt.juv')))
(MCMCsummary(mcmc_results_burned, params=c('beta.peakN')))
(MCMCsummary(mcmc_results_burned, params=c('phi.J')))


MCMCtrace(mcmc_results_burned, params=c('beta.ms','beta.peakN'), pdf=F)
MCMCtrace(mcmc_results_burned, params=c('beta.peakN'), pdf=F)

#Compute mean mismatch by year
#sim_juvs%>%dplyr::rename(time=an_B)%>%group_by(time)%>%dplyr::summarize(average_mismatch=mean(mismatch.all))->mean_mismatch

#Scaling parameters
scale.ms.mean<-10.9
scale.ms.sd<-5.9

#Join mismatch data and juvenile survival estimations
check_ms_effect<-mean_mismatch%>%
  left_join(comp.survival%>%filter(parameter=='jeunes'), by='time')%>%
  rename(surv.mean=mean.est,surv.lci=lci.est,surv.uci=uci.est)%>%
  left_join(comp.ms,by='time')

#Predictions directly from MCMC chains
preds_mismatch_effect<-rbind(mcmc_results_burned$chain1[,1:100],mcmc_results_burned$chain2[,1:100],mcmc_results_burned$chain2[,1:100])
#preds_mismatch_effect<-rbind(mcmc_results_burned$chain2[,1:100],mcmc_results_burned$chain2[,1:100])

#Keep only 95% of samples
vals<-apply(preds_mismatch_effect, MARGIN = 2, FUN = function(x){sort(x)[c(round(0.025*length(x)),round(0.5*length(x)),round(0.975*length(x)))]} )

#Compute confidence intervals for mismatch predictions
CI_mismatch<-pivot_longer(as.data.frame(vals),names_to='xvalue', cols=c(1:100))
CI_mismatch<-data.frame(LCI=CI_mismatch[1:100,2],mean=CI_mismatch[101:200,2],UCI=CI_mismatch[201:300,2])

#Compute range of mismatch for predictions used in model
range.mismatch.scaled<-seq(from=(min(mismatch)-scale.ms.mean)/scale.ms.sd, to=(max(mismatch)-scale.ms.mean)/scale.ms.sd, length.out=100)

#Pack all information in a dataframe
effect_mismatch<-cbind(CI_mismatch, range.mismatch.scaled)
names(effect_mismatch)<-c('LCI','mean','UCI','range_mismatch.scaled')

#Compute the simulated effect based on the parameter used and the range of mismatch values fed to model
effect_mismatch<-effect_mismatch%>%
  mutate(mismatch_original=range_mismatch.scaled*scale.ms.sd+scale.ms.mean)#%>%
  #mutate(sim_effect=plogis(-0.29+range_mismatch.scaled*-0.479))






beta.ms<-(MCMCsummary(mcmc_results_burned, params=c('beta.ms')))$mean
(MCMCsummary(mcmc_results_burned, params=c('beta.hunt.juv')))
beta.peakN<-(MCMCsummary(mcmc_results_burned, params=c('beta.peakN')))$mean
phi.J<-(MCMCsummary(mcmc_results_burned, params=c('phi.J')))$mean


pheno$peakN_scaled<-((pheno$peakN-mean(pheno$peakN))/sd(pheno$peakN))


s.pred<-expand.grid(ms.scaled=seq(from=(min(mismatch)-scale.ms.mean)/scale.ms.sd, to=(max(mismatch)-scale.ms.mean)/scale.ms.sd, length.out=30), 
                    peakN.scaled=seq(from=min(pheno$peakN_scaled), to=max(pheno$peakN_scaled), length.out=30),
                    survival=NA)

s.pred$mismatch_orig<-s.pred$ms.scaled*scale.ms.sd+scale.ms.mean

for(i in 1:nrow(s.pred)){
  
  
  s.pred$survival[i]<-plogis(phi.J+beta.ms*s.pred$ms.scaled[i]+beta.peakN*s.pred$peakN.scaled[i])
  
  
}





ms.scaledz=seq(from=(min(mismatch)-scale.ms.mean)/scale.ms.sd, to=(max(mismatch)-scale.ms.mean)/scale.ms.sd, length.out=30)
peakN.scaledz=seq(from=min(pheno$peakN_scaled), to=max(pheno$peakN_scaled), length.out=30)
s.predz<-matrix(nrow=30,ncol=30)

for(i in 1:length(ms.scaledz)){
  
  for(j in 1:length(peakN.scaledz)){
    
    s.predz[i,j]<-plogis(phi.J+beta.ms*ms.scaledz[i]+beta.peakN*peakN.scaledz[j])
  }
  
}

library(plotly)

plot_ly(alpha = 0.8,) %>% 
  add_trace(data = s.pred,  x=s.pred$ms.scaled, y=s.pred$peakN.scaled, z=s.pred$survival, type="mesh3d", alpha=0.8)%>%
  add_trace( x=yr_ms_surv$mismatch, y=yr_ms_surv$peakN_scaled, z=yr_ms_surv$survival, type='scatter3d', size=yr_ms_surv$N)


fig<-plot_ly(z=s.predz) %>% 
  add_surface(alpha=0.5)%>%
  add_trace(data = s.pred,  x=s.pred$ms.scaled, y=s.pred$peakN.scaled, z=s.pred$survival, type="gridlines", color=s.pred$survival)

  layout(xaxis = list(title = 'Mismatch'), 
         yaxis = list(title = 'Phenology'), 
         legend = list(title=list(text='Survival')))



library(lattice)
  trellis.par.set(canonical.theme(color = FALSE))
wireframe(s.predz, row.values = ms.scaledz*scale.ms.sd+scale.ms.mean, column.values = peakN.scaledz*sd(pheno$peakN)+mean(pheno$peakN), zlab = 'Survival', xlab="Mismatch", ylab='Spring \nphenology',
          drape=T,screen = list(z = -40, x = -60))

install.packages('TeachingDemos')
library(TeachingDemos)
wireframe( x=s.pred$ms.scaled, y=s.pred$peakN.scaled, z=s.pred$survival)

rotate.wireframe( s.predz, row.values = ms.scaledz, col.values=peakN.scaledz, zlab = 'survival', xlab="Mismatch", ylab='Phenology',
                  drape=T)
par(mfrow=c(1,1))
persp(x = ms.scaledz, y=peakN.scaledz, z=s.predz,theta = 45, phi=30,zlab = 'survival', xlab="Mismatch", ylab='Phenology',nticks = 10,col = c('red','blue','green'))




#Plot mismatch effect estimated vs the one simulated
Fig2<-ggplot(effect_mismatch,
       aes(x=mismatch_original,
           y=(mean)))+
  geom_line()+
  #geom_line(aes(y=sim_effect), col='red', lty=2)+
  geom_ribbon(aes(ymax=UCI, ymin=LCI), alpha=0.3)+
  scale_x_continuous(name='Mismatch between hatching date and date of peak plant quality (days)')+
  scale_y_continuous(name='Juvenile survival')+
  geom_point(data=check_ms_effect, aes(x=ms.mean.est,y=surv.mean))+
  geom_errorbar(data=check_ms_effect, aes(x=ms.mean.est,y=surv.mean, ymin=surv.lci,ymax=surv.uci))+
  #geom_smooth(data=check_ms_effect, aes(x=ms.mean.est,y=surv.mean), method=lm)+
  theme_classic()
  #geom_point(data=check_ms_effect, aes(x=mean_ms_wbtg,y=surv.mean), col='red')

ggsave(Fig2, file='~/Doc/MSs/MS_mismatch_juveniles/MS/figures/Survival vs mismatch.JPG', height=5, width=6)



Fig2<-ggplot(effect_mismatch,
             aes(x=mismatch_original,
                 y=(mean)))+
  geom_line()+
  #geom_line(aes(y=sim_effect), col='red', lty=2)+
  geom_ribbon(aes(ymax=UCI, ymin=LCI), alpha=0.3)+
  scale_x_continuous(name='Mismatch between hatching date and date of peak plant quality (days)')+
  scale_y_continuous(name='Juvenile survival')+
  geom_point(data=check_ms_effect, aes(x=ms.mean.est,y=surv.mean))+
  geom_errorbar(data=check_ms_effect, aes(x=ms.mean.est,y=surv.mean, ymin=surv.lci,ymax=surv.uci))+
  #geom_smooth(data=check_ms_effect, aes(x=ms.mean.est,y=surv.mean), method=lm)+
  theme_classic()
#geom_point(data=check_ms_effect, aes(x=mean_ms_wbtg,y=surv.mean), col='red')

ggplot(effect_mismatch,
       aes(x=mismatch_original,
           y=(mean)))+
  geom_line()+
  #geom_line(aes(y=sim_effect), col='red', lty=2)+
  geom_ribbon(aes(ymax=UCI, ymin=LCI), alpha=0.3)+
  scale_x_continuous(name='Mismatch between peak plant quality index and hatching date (days)')+
  scale_y_continuous(name='Juvenile survival')
  # geom_point(data=check_ms_effect, aes(x=ms.mean.est,y=surv.mean, col=year))+
  # geom_errorbar(data=check_ms_effect, aes(x=ms.mean.est,y=surv.mean, ymin=surv.lci,ymax=surv.uci))+
  # ggtitle(label='ANALYSE Données réelles')+
  geom_smooth(data=check_ms_effect, aes(x=ms.mean.est,y=surv.mean), method=lm)
#geom_point(data=check_ms_effect, aes(x=mean_ms_wbtg,y=surv.mean), col='red')
  
#geom_point(data=check_ms_effect, aes(x=average_mismatch,y=sim), col='red')


ggplot(check_ms_effect%>%filter(year>1990),
       aes(x=ms.mean.est,
           y=surv.mean,
           col=as.factor(year)))+
  geom_point()+
  geom_errorbar(data=check_ms_effect%>%filter(year>1990)%>%mutate(period=ifelse(year<2000,1,0)), aes(ymin=surv.lci,ymax=surv.uci))+
 geom_smooth(method=lm)+
  geom_line(data=effect_mismatch%>%mutate(period=0),aes(x=mismatch_original,y=mean), lty=2)+
  geom_ribbon(data=effect_mismatch%>%mutate(period=0),aes(x=mismatch_original,y=mean,ymax=UCI, ymin=LCI), alpha=0.3)+
  scale_x_continuous(name='Mismatch (days)')+
  scale_y_continuous(name='Juvenile survival')
  geom_point(data=check_ms_effect, aes(x=mean_ms_wbtg,y=surv.mean), col='green')
#geom_point(data=check_ms_effect, aes(x=average_mismatch,y=sim), col='red')

  ggplot(check_ms_effect%>%left_join(pheno, by='year'),
         aes(x=peakN,
             y=surv.mean))+
    geom_point()+
    geom_errorbar(data=check_ms_effect%>%left_join(pheno, by='year')%>%filter(year>1990)%>%mutate(period=ifelse(year<2000,1,0)), aes(ymin=surv.lci,ymax=surv.uci))+
    geom_smooth(method=lm)+
    #geom_line(data=effect_mismatch%>%mutate(period=0),aes(x=mismatch_original,y=mean), lty=2)+
    #geom_ribbon(data=effect_mismatch%>%mutate(period=0),aes(x=mismatch_original,y=mean,ymax=UCI, ymin=LCI), alpha=0.3)+
    scale_x_continuous(name='Phenology (days)')+
    scale_y_continuous(name='Juvenile survival')
  
  
  
  
  
  

# ggplot(check_ms_effect%>%
#          mutate(hunt=ifelse(time<14,'nohunt','with hunt')),
#        aes(x=average_mismatch,
#            y=sim,
#            col=hunt))+
#   geom_point()+
#   #geom_line()+
#   #geom_line(aes(y=sim_effect), col='red', lty=2)+
#   #geom_ribbon(aes(ymax=UCI, ymin=LCI), alpha=0.3)
# #geom_point(data=check_ms_effect, aes(x=average_mismatch,y=mean.est), col='green')+
# #geom_point(data=check_ms_effect, aes(x=average_mismatch,y=sim), col='red')
#   geom_smooth(method=lm)+
#   geom_line(data=effect_mismatch%>%mutate(hunt='nohunt'), aes(x=mismatch_original, y=mean))


ggplot(data=check_ms_effect,
       aes(x=year, y=ms.mean.est))+
  geom_point()+
  geom_errorbar(aes(ymax=ms.mn.uci, ymin=ms.mn.lci))+
  geom_line()+
  geom_point(aes(y=mean_ms_wbtg), col='blue')+
  geom_errorbar(aes(y=mean_ms_wbtg, ymax=mean_ms_wbtg+1.96*sd_ms_wbtg, ymin=mean_ms_wbtg-1.96*sd_ms_wbtg), col='blue')
  



snow_onset<-read_delim(file='~/Doc/juvmismatch/data/Snow-onset-date-true.txt', delim=';')%>%
  rename(year1=year, year=year.fall)%>%
  left_join(peakN_dat, by='year')%>%
  mutate(fav.cond=snow.onset-peakN)



check_ms_effect$hatch<-all.data$N.dat$med_hatch
check_ms_effect$peakN<-all.data$N.dat$peakN
random_time_effect<-MCMCsummary(mcmc_results_burned, param='eps.phiJ.t')%>%
  dplyr::rename(mean=mean,sd=sd,LCI="2.5%",UCI="97.5%",med="50%",Rhat=Rhat,n.eff=n.eff)%>%
  mutate(year=1990:2018)%>%
  left_join(snow_onset, by='year')

ggplot(random_time_effect, aes(x=fav.cond, y=mean))+
  geom_point()+
  geom_errorbar(aes(ymax=UCI,ymin=LCI))+
  geom_smooth(method=lm)


summary(lm(data=random_time_effect, mean~fav.cond))


est.mismatch<-MCMCsummary(mcmc_results_burned, param='mean_ms_all')

beta.peakN<-MCMCsummary(mcmc_results_burned, param='beta.peakN')



med_hatch<-all.data$N.dat$med_hatch


figS4.2<-ggplot(pheno, aes(x=peakN, y=med_hatch))+
  geom_point()+
  geom_smooth(method=lm)+
  geom_abline(slope=1, intercept=0, lty=2)+
  coord_cartesian(ylim=c(165,200), xlim=c(165,200))+
  scale_y_continuous(name='Median hatching date')+
  scale_x_continuous(name='NDVI50 date (Index of peak plant quality)')+
  theme_classic()+
  labs(tag='B')





figS4.1<-ggplot(pheno, aes(x=year, y=peakN))+
  geom_point()+
  geom_line()+
  geom_line(aes(y=med_hatch), lty=2)+
  geom_point(aes(x=year, y=med_hatch),size=2)+
  geom_point(aes(x=year, y=med_hatch), col='white')+
  scale_x_continuous(name='Year', breaks=seq(from=1990,to=2020, by=5))+
  scale_y_continuous(name='Day of year')+
  theme_classic()+
  labs(tag='A')

#ggsave(figS4, file='~/Doc/MSs/MS_mismatch_juveniles/MS/figures/hatching vs peak nitrogen.JPG', width=5, height=5)

library(gridExtra)

figS4<-grid.arrange(figS4.1, figS4.2, nrow=2)

ggsave(figS4, file='~/Doc/MSs/MS_mismatch_juveniles/MS/figures/Figs4.JPG', width=5, height=6)


summary(lm(data=pheno, med_hatch~peakN))


comp_ms_raneff<-data.frame(re.y=random_time_effect$mean[2:29], ms=est.mismatch$mean, sd_ms=sd_ms, pheno_h=med_hatch[2:29],pheno_N=check_ms_effect$peakN[2:29])
  

ggplot(goose.data, aes(y=mismatch, x=peakN, col=year))+
  geom_jitter(alpha=0.4, width=0.3, height=0.2)+
  geom_smooth(method=lm)

ggplot(check_ms_effect%>%filter(year!=1992), aes(y=surv.mean, x=peakN))+
  geom_point()+
  geom_smooth(method=lm)

ggplot(comp_ms_raneff,
       aes(x=re.y,y=ms))+
  geom_point()+
  geom_smooth(method='lm')


ggplot(comp_ms_raneff,
       aes(y=re.y,x=pheno_N))+
  geom_point()+
  geom_smooth(method='lm')

ggplot(comp_ms_raneff,
       aes(y=ms,x=pheno_N))+
  geom_point()+
  geom_smooth(method='lm')



ggplot(data=check_ms_effect,
       aes(x=hatch, y=mean_ms_wbtg))+
  geom_point()+
  scale_y_continuous(name='Mismatch annuel moyen\n(webtags)')+
  scale_x_continuous(name="Date médiane d'éclosion")+
  geom_smooth(method='lm')

ggplot(data=check_ms_effect,
       aes(x=hatch, y=peakN))+
  geom_point()+
  scale_y_continuous(name="Date pic d'azote")+
  scale_x_continuous(name="Date médiane d'éclosion")+
  geom_smooth(method='lm')





ggplot(data=comp_ms_raneff,
       aes(x=ms, y=re.y))+
  geom_point()+
  geom_smooth(method=lm, lwd=0.75, alpha=0.3)+
  scale_x_continuous(name="Mismatch")+
  scale_y_continuous(name="Random year effect")+
  ggtitle(label='ANALYSE DONNÉES RÉELLES')
summary(lm(data=comp_ms_raneff,re.y~scale(ms)))


comp_ms_raneff$time<-2:29
comp_ms_raneff<-comp_ms_raneff%>%
  mutate(year=time+1989)
#Check if mismatch is correlated to harvest or harvest rate
harvest<-read_csv2('~/Doc/Data/harvest_gilles_excel/gsg_harvest_ad_juv.csv')



mismatch_harvest<-comp_ms_raneff%>%
  inner_join(harvest, by='year')%>%
  mutate(hr_juv_fall=kill_juv_fall/fall_pop_jv,
         wint_pop_juv=fall_pop_jv-kill_juv_fall)%>%
  mutate(hr_juv_wint=kill_juv_US_reg/wint_pop_juv)

mismatch_harvest$ms_wbtg<-check_ms_effect$mean_ms_wbtg[2:29]


ggplot(mismatch_harvest%>%filter(year>1998),
       aes(x=tot_kill_jv,y=ms_wbtg))+
  geom_point()+
  geom_smooth(method='lm')


summary(lm(mismatch_harvest, formula=kill_juv_fall~ms))


ggplot(mismatch_harvest,
       aes(x=ms,y=hr_juv_wint))+
  geom_point()+
  #coord_cartesian(ylim=c(0,150000))+
  geom_smooth(method='lm')


goose.data%>%
  #filter(ageB=='juv')%>%
  group_by(year,ageB)%>%
  dplyr::summarize(N=n(), peakN=mean(peakN))%>%
  pivot_wider(names_from=ageB, values_from=N)%>%
  mutate(ratio=juv/ad)%>%
  ggplot(aes(x=peakN, y=ratio))+
  geom_point()+
  geom_smooth(method='lm')



######################################################################################
  #Mismatch bin
######################################################################################
  all.data<-readRDS("~/Doc/juvmismatch/data/capt_hist_AY_1990_2019_measures_pheno.RDS")
  
  #Annual date of peak nitrogen in plants
  peakN<-all.data$N.dat
  
  # Compute time of first capture for each individual
  get.first <- function(x) min(which(x!=0))
  f.all <- apply(all.data$capt.hist.final[2:31], 1, get.first)
  
  #Ientify ID of birds marked on last occasion and remove them as they are not informative for survival analysis
  marked.last.occ<-which(f.all==30)
  goose.data<-all.data$capt.hist.final[-marked.last.occ,]
  
  #Sample data to test if model runs on small # of birds
  #####################################################################################################################################
  # goose.wbtgs<-goose.data[which(goose.data$WT==1),][seq(1,2312,length.out=1000),]
  # table(goose.wbtgs$year)
  # 
  # goose.data<-goose.data[seq(1,nrow(goose.data), length.out=1000),]
  # 
  # goose.data<-rbind(goose.wbtgs,goose.data)
  #####################################################################################################################################
  
  
  #Capture history
  CH<-goose.data[,2:31]
  
  #Determine occasion of marking for each individual
  get.first <- function(x) min(which(x!=0))
  f <- as.vector(apply(CH, 1, get.first))
  
  
  #Compute number of individuals
  nind<-dim(goose.data)[1]
  
  #Define time indices for each period with different hunting regulations
  period1<-1:8     #Historical hunting regulations (1990-1998)
  period2<-9:18    #Special measures in Canada only (1998-2008)
  period3<-19:30   #Special measures in Canada and the USA (2009-2019)
  
  #Determine sex of each individual (1 male; 2 female) from group number
  sex<-ifelse(goose.data$group%in%c(1,3),1,2)
  table(sex)
  
  #Determine # of occasions
  n.occasions <- dim(CH)[2]
  
  
  #Get ages of individuals
  age<-ifelse(goose.data$ageB=='ad',2,1)
  #Get lineID of juveniles
  juv <- which(age==1)
  ad  <- which(age==2)
  
  
  
  
  # test.list<-list()
  # 
  # test.list[[1]]<-c(1,2,3,4,5)
  # names(test.list)<-'v1'
  # 
  # 
  # 
  # 
  # 
  # K <- max(2:(n.occasions-1))
  # f.juv.list <- lapply(2:K, function(k) nimbleType(name = paste0('v',k), type = 'double', dim = length(juv.list[[k]])))
  # f.juv.list_def <- nimbleList(f.juv.list)
  # argList <- lapply(2:K, function(k) juv.list[[k]])
  # names(argList) <- paste0('v', 2:K)
  # f.juv.index <- do.call(f.juv.list_def$new, argList)
  
  
  ind.mismatch<-goose.data$mismatch[which(age==1)]
  
  #Remove mismatch info for some individuals
  #ind.mismatch[samp.mask]<-NA #mismatch by ID position
  ID.ms.kwn <- which(goose.data$WT==1)
  ID.ms.unk<-c(which(goose.data$WT==0),ad)
  
  #first.z<-IS
  #Get initial observation
  #first.y<-apply(CH,1,get.z.y)
  
  
  # Recode CH matrix: note, a 0 is not allowed!
  # 1 = alive and in study are, 2 = recovered dead, 3 = not seen or recovered
  rCH <- CH # Recoded CH
  rCH[rCH==0] <- 3
  
  
  #Now using scaled approximation since only going to predict in the range of known values anyway
  average_yearly_mismatch<-rep(NA, times=max(unique(f)))
  for(t in 1:max(f)){
    
    ID_yr_t<-which(f[ID.ms.kwn]==t)
    
    average_yearly_mismatch[t]<-mean(ind.mismatch[ID.ms.kwn][ID_yr_t])
    
    
  }
  
  #No webtags in 1990, and no primaries measured, pretty much impossible to estimate juvenile survival in that year. Just dont make predictions for 1990 for juvies I guess. 
  average_yearly_mismatch[1]<-mean(average_yearly_mismatch[2:max(unique(f))])
  
  
  #Scaling now done in the model 
  #mean_ms<-(average_yearly_mismatch$mean.ms-scale.mis.mean)/scale.mis.sd #to predict actual yearly survival
  
  #scale.mis.yr.mean<-mean(average_yearly_mismatch)
  #scale.mis.yr.sd<-sd(average_yearly_mismatch)
  #mismatch.yr.scaled<-(average_yearly_mismatch-scale.mis.yr.mean)/scale.mis.yr.sd
  
  #scale(ind.mismatch[ID.ms.kwn])
  
  #Deal with discretized mismatch values
  #Define a mean and sd that are generally in the vicinity of real values to do some scaling
  scale.ms.mean<-10.9
  scale.ms.sd<-5.9
  
  #Create some potential integer mismatch values
  pot.ms.vals<-seq(from=-35, to=75)
  
  #'Approx' scale them with some mean and sd that will be generated by the data
  scaled.pot.ms<-(pot.ms.vals-scale.ms.mean)/scale.ms.sd
  
  #Create index for each of those values
  index.ms.values<-pot.ms.vals-min(pot.ms.vals)+1
  
  #Create vector to classify individual mismatch values (ranging from -30 to 70) into bins of 3 days
  ms.class.vec<-rep(NA, times=length(scaled.pot.ms))
  
  ms.class.vec[1:30]<-1
  range.possible.mismatch<-c(-5:33)
  df.range.possible.mismatch<- data.frame(real.values=range.possible.mismatch,
                                          reclass=c(2,2,2,2,3,3,3,4,4,4,4,5,5,5,5,6,6,6,6,7,7,7,7,7,8,8,8,8,8,9,9,9,9,9,10,10,10,10,10))
  ms.class.vec[which(pot.ms.vals %in% range.possible.mismatch)]<-df.range.possible.mismatch$reclass
  ms.class.vec[(which(pot.ms.vals == max(range.possible.mismatch))+1):length(ms.class.vec)]<-11
  
  
  #Compute mean of scaled ms value for each mismatch bin
  info.bin.ms<-data.frame(real.ms=pot.ms.vals,scaled_ms=scaled.pot.ms, reclass.val=ms.class.vec)
  
  average.bin.ms.scaled<-rep(NA, times=length(unique(ms.class.vec)))
  
  for(i in unique(ms.class.vec)){
    average.bin.ms.scaled[i]<-mean(info.bin.ms$scaled_ms[which(info.bin.ms$reclass.val==i)])
  }
  
  # mean of mcmc samples for mismatch values >33 = 36, so we use scaled value of mismatch = 36 to plug in for all mismatches >33
  # Similarly, we use mismatch for -7 for all mismatch values < -5
  average.bin.ms.scaled[c(1,11)]<-c(-3.10,3.77)
  

  
#Mismatch effect bins
summary.S.pred.ms.bin<-MCMCsummary(mcmc_out, params = 'S.pred.ms.bin')
  
  
summary.S.pred.ms.bin<-summary.S.pred.ms.bin%>%
  dplyr::select(mean,lci="2.5%",uci="97.5%")%>%
  mutate(mean=(mean),
         lci=(lci),
         uci=(uci),
         mismatch=average.bin.ms.scaled*5.9+10.9)
  
  
  
ggplot(effect_mismatch,
       aes(x=mismatch_original,
           y=(mean)))+
  #geom_line()+
  #geom_line(aes(y=sim_effect), col='red', lty=2)+
  #geom_ribbon(aes(ymax=UCI, ymin=LCI), alpha=0.3)+
  scale_x_continuous(name='Mismatch (days)')+
  scale_y_continuous(name='Juvenile survival')+
  geom_point(data=check_ms_effect, aes(x=ms.mean.est,y=surv.mean), col='black')+
  geom_errorbar(data=check_ms_effect, aes(x=ms.mean.est,y=surv.mean, ymin=surv.lci,ymax=surv.uci), col='green')+
  geom_point(data=summary.S.pred.ms.bin%>%filter(mismatch>-4, mismatch<32), aes(x=mismatch,y=mean), col='red',shape=2)+
  geom_errorbar(data=summary.S.pred.ms.bin%>%filter(mismatch>-4, mismatch<32), aes(x=mismatch,y=mean, ymin=lci,ymax=uci), col='red')+
  geom_smooth(data=check_ms_effect, aes(x=ms.mean.est,y=surv.mean),method=lm, lty=2)
  

  
  

#Check age preds
#Load results from 3 chains
c1r1a<-readRDS(paste0(wd.save,"result_chain1/chain1_run1_age.RDS"))
c1r2a<-readRDS(paste0(wd.save,"result_chain1/chain1_run2_age.RDS"))
c1r3a<-readRDS(paste0(wd.save,"result_chain1/chain1_run3_age.RDS"))
c1r4a<-readRDS(paste0(wd.save,"result_chain1/chain1_run4_age.RDS"))
c1r5a<-readRDS(paste0(wd.save,"result_chain1/chain1_run5_age.RDS"))
c1r6a<-readRDS(paste0(wd.save,"result_chain1/chain1_run6_age.RDS"))
c1r7a<-readRDS(paste0(wd.save,"result_chain1/chain1_run7_age.RDS"))
c1r8a<-readRDS(paste0(wd.save,"result_chain1/chain1_run8_age.RDS"))
c1r9a<-readRDS(paste0(wd.save,"result_chain1/chain1_run9_age.RDS"))

c2r1a<-readRDS(paste0(wd.save,"result_chain2/chain2_run1_age.RDS"))
c2r2a<-readRDS(paste0(wd.save,"result_chain2/chain2_run2_age.RDS"))
c2r3a<-readRDS(paste0(wd.save,"result_chain2/chain2_run3_age.RDS"))
c2r4a<-readRDS(paste0(wd.save,"result_chain2/chain2_run4_age.RDS"))
c2r5a<-readRDS(paste0(wd.save,"result_chain2/chain2_run5_age.RDS"))
c2r6a<-readRDS(paste0(wd.save,"result_chain2/chain2_run6_age.RDS"))
c2r7a<-readRDS(paste0(wd.save,"result_chain2/chain2_run7_age.RDS"))
c2r8a<-readRDS(paste0(wd.save,"result_chain2/chain2_run8_age.RDS"))
c2r9a<-readRDS(paste0(wd.save,"result_chain2/chain2_run9_age.RDS"))

c3r1a<-readRDS(paste0(wd.save,"result_chain3/chain3_run1_age.RDS"))
c3r2a<-readRDS(paste0(wd.save,"result_chain3/chain3_run2_age.RDS"))
c3r3a<-readRDS(paste0(wd.save,"result_chain3/chain3_run3_age.RDS"))
c3r4a<-readRDS(paste0(wd.save,"result_chain3/chain3_run4_age.RDS"))
c3r5a<-readRDS(paste0(wd.save,"result_chain3/chain3_run5_age.RDS"))
c3r6a<-readRDS(paste0(wd.save,"result_chain3/chain3_run6_age.RDS"))
c3r7a<-readRDS(paste0(wd.save,"result_chain3/chain3_run7_age.RDS"))
c3r8a<-readRDS(paste0(wd.save,"result_chain3/chain3_run8_age.RDS"))
c3r9a<-readRDS(paste0(wd.save,"result_chain3/chain3_run9_age.RDS"))


#Bind chain runs together
chain1_age<-rbind(c1r1a,c1r2a)#,c1r3,c1r4,c1r5,c1r6,c1r7,c1r8,c1r9)#,c1r10,c1r11,c1r12,c1r13,c1r14,c1r15)
chain2_age<-rbind(c2r1a,c2r2a)#,c2r3,c2r4,c2r5,c2r6,c2r7,c2r8,c2r9)#,c2r10,c2r11,c2r12,c2r13,c2r14)
chain3_age<-rbind(c3r1a,c3r2a)#,c3r3,c3r4,c3r5,c3r6,c3r7,c3r8,c3r9)#,c3r10,c3r11,c3r12,c3r13,c3r14)

# Remove columns with no estimations (i.e. t=1 for capture, recovery, and their random time effects)
no_est<-as.numeric(which(c1r1a[2,]==0))

dim1<-min(dim(chain1_age)[1],dim(chain2_age)[1],dim(chain3_age)[1])


#Put in a list for MCMCvis package
mcmc_out_age<-list(chain1=chain1_age[1:dim1,],chain2=chain2_age[1:dim1,],chain3=chain3_age[1:dim1,])



summary_age_est<-MCMCsummary(mcmc_out_age)


age_ests<-data.frame(id=1:nrow(summary_age_est),
                     mean.est=summary_age_est$mean-35,
                     lci.est=summary_age_est$"2.5%"-35,
                     uci.est=summary_age_est$"97.5%"-35)


ggplot(age_ests,
       aes(y=mean.est,
           x=id))+
  geom_point()+
  geom_errorbar(aes(ymax=uci.est,ymin=lci.est))



ggplot(data=comp.survival%>%filter(parameter=='adultes'),
       aes(y=mean.est,
           x=time))+
  geom_point()+
  geom_line()+
  geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)




#Compare SJ_ts
(summary.survie<-MCMCsummary(mcmc_results_burned, params=c('Sj.t','Sj.t.new')))
summary.survie<-bind_rows(summary.survie[1:29,],summary.survie[30,],summary.survie[30:57,])
summary.survie[30,]<-NA

comp.survival<-data.frame(parameter=rep(c('old','new'), each=nrow(summary.survie)/2),
                          time=rep(1:(nrow(summary.survie)/2),times=2),
                          #sim=c(actual.survival$'Survie adultes',actual.survival$'Survie jeunes'),
                          mean.est=summary.survie$mean,
                          lci.est=summary.survie$"2.5%",
                          uci.est=summary.survie$"97.5%")

#Graph adult survival
# ggplot(data=comp.survival%>%filter(parameter=='adultes'),
#        aes(y=mean.est,
#            x=time))+
#   geom_point()+
#   geom_line()+
#   geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)
# #geom_point(aes(y=sim), col='red')+
# #geom_line(aes(y=sim), col='red')
# 
# #Graph juvenile survival
# ggplot(data=comp.survival%>%filter(parameter=='jeunes'),
#        aes(y=mean.est,
#            x=time))+
#   geom_point()+
#   geom_line()+
#   geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)
# #geom_point(aes(y=sim), col='red')+
# #geom_line(aes(y=sim), col='red')

ggplot(data=comp.survival,
       aes(y=mean.est,
           x=time,
           col=parameter))+
  geom_point()+
  geom_line()+
  geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)
#geom_point(aes(y=sim), col='red')+
#geom_line(aes(y=sim), col='red')

############################################################################################################################
############################################################################################################################
###################Check with only diff estimations chain2#############################################################################################



mcmc_results_burned<-chain2[200:2800,]

chain2[200:2800,-c(no_est)]
#Survie adulte ####
(summary.survie<-MCMCsummary(mcmc_results_burned, params=c('Sa','Sj.t.new')))
summary.survie<-bind_rows(summary.survie[1:29,],summary.survie[30,],summary.survie[30:57,])
summary.survie[30,]<-NA

comp.survival<-data.frame(parameter=rep(c('adultes','jeunes'), each=nrow(summary.survie)/2),
                          time=rep(1:(nrow(summary.survie)/2),times=2),
                          #sim=c(actual.survival$'Survie adultes',actual.survival$'Survie jeunes'),
                          mean.est=summary.survie$mean,
                          lci.est=summary.survie$"2.5%",
                          uci.est=summary.survie$"97.5%")

#Graph adult survival
ggplot(data=comp.survival%>%filter(parameter=='adultes'),
       aes(y=mean.est,
           x=time))+
  geom_point()+
  geom_line()+
  geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)
#geom_point(aes(y=sim), col='red')+
#geom_line(aes(y=sim), col='red')

#Graph juvenile survival
ggplot(data=comp.survival%>%filter(parameter=='jeunes'),
       aes(y=mean.est,
           x=time))+
  geom_point()+
  geom_line()+
  geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)
#geom_point(aes(y=sim), col='red')+
#geom_line(aes(y=sim), col='red')

ggplot(data=comp.survival,
       aes(y=mean.est,
           x=time,
           shape=parameter))+
  geom_point()+
  geom_line()+
  geom_errorbar(aes(ymax=uci.est,ymin=lci.est), width=0.5)+
  coord_cartesian(ylim=c(0,1))


#Join mismatch data and juvenile survival estimations
check_ms_effect<-mean_mismatch%>%
  left_join(comp.survival%>%filter(parameter=='jeunes'), by='time')%>%
  rename(surv.mean=mean.est,surv.lci=lci.est,surv.uci=uci.est)%>%
  left_join(comp.ms,by='time')

#Predictions directly from MCMC chains
preds_mismatch_effect<-rbind(chain2[100:2900,1:100])

#Keep only 95% of samples
vals<-apply(preds_mismatch_effect, MARGIN = 2, FUN = function(x){sort(x)[c(round(0.025*length(x)),round(0.5*length(x)),round(0.975*length(x)))]} )

#Compute confidence intervals for mismatch predictions
CI_mismatch<-pivot_longer(as.data.frame(vals),names_to='xvalue', cols=c(1:100))
CI_mismatch<-data.frame(LCI=CI_mismatch[1:100,2],mean=CI_mismatch[101:200,2],UCI=CI_mismatch[201:300,2])

#Compute range of mismatch for predictions used in model
range.mismatch.scaled<-seq(from=(min(mismatch)-scale.ms.mean)/scale.ms.sd, to=(max(mismatch)-scale.ms.mean)/scale.ms.sd, length.out=100)

#Pack all information in a dataframe
effect_mismatch<-cbind(CI_mismatch, range.mismatch.scaled)
names(effect_mismatch)<-c('LCI','mean','UCI','range_mismatch.scaled')

#Compute the simulated effect based on the parameter used and the range of mismatch values fed to model
effect_mismatch<-effect_mismatch%>%
  mutate(mismatch_original=range_mismatch.scaled*scale.ms.sd+scale.ms.mean)#%>%
#mutate(sim_effect=plogis(-0.29+range_mismatch.scaled*-0.479))

#Plot mismatch effect estimated vs the one simulated
ggplot(effect_mismatch,
       aes(x=mismatch_original,
           y=(mean)))+
  geom_line()+
  #geom_line(aes(y=sim_effect), col='red', lty=2)+
  geom_ribbon(aes(ymax=UCI, ymin=LCI), alpha=0.3)+
  scale_x_continuous(name='Mismatch (days)')+
  scale_y_continuous(name='Juvenile survival')+
  geom_point(data=check_ms_effect, aes(x=ms.mean.est,y=surv.mean), col='black')+
  geom_errorbar(data=check_ms_effect, aes(x=ms.mean.est,y=surv.mean, ymin=surv.lci,ymax=surv.uci))+
  ggtitle(label='ANALYSE Données réelles')
geom_point(data=check_ms_effect, aes(x=mean_ms_wbtg,y=surv.mean), col='red')







random_time_effect<-MCMCsummary(chain2[100:2800,], param='eps.phiJ.t')
MCMCtrace(chain2[100:2800,], param='eps.phiJ.t', pdf=F)
est.mismatch<-MCMCsummary(chain2[100:2800,], param='mean_ms_all')


comp_ms_raneff<-data.frame(re.y=random_time_effect$mean[2:29], ms=est.mismatch$mean)


pheno<-all.data$N.dat


ggplot(goose.data%>%filter(ageB=='juv'),
       aes(x=peakN,y=mismatch, col=year))+
  geom_jitter(width=0.2, height=0.3, alpha=0.4)+
  scale_x_continuous(name="Pic d'azote\n(date 50% NDVI)")+
  scale_y_continuous(name= "Mismatch\n(webtags)")+
  geom_smooth(method=lm)


ggplot(pheno, aes(x=year, y=mismatch.wbtg))+
  geom_point()+
  coord_cartesian(ylim=c(0,30))+
  geom_smooth(method='lm')


pheno<-pheno%>%
  mutate(mismatch_nests=med_hatch-peakN)%>%
  mutate(diff_ms=mismatch.wbtg-mismatch_nests)


hist(pheno$diff_ms)





ggplot(comp_ms_raneff,
       aes(x=re.y,y=ms))+
  geom_point()+
  geom_smooth(method='lm')

ggplot(data=comp_ms_raneff,
       aes(x=re.y, y=ms))+
  geom_point()+
  geom_smooth(method=lm, lwd=0.75, alpha=0.3)+
  scale_y_continuous(name="Mismatch")+
  scale_x_continuous(name="Random year effect")+
  ggtitle(label='ANALYSE DONNÉES RÉELLES')
summary(lm(data=comp_ms_raneff,re.y~scale(ms)))


#Peak nitrogen vs year
ggplot(data=all.data$N.dat,
       aes(x=year, y=peakN))+
  geom_point()+
  theme_classic()+
  #geom_line()+
  geom_smooth(method='lm')

#Median hatch date vs year
ggplot(data=all.data$N.dat,
       aes(x=year, y=med_hatch))+
  geom_point()+
  theme_classic()+
  #geom_line()+
  geom_smooth(method='lm')

#Mean mismatch vs. year
ggplot(data=all.data$N.dat,
       aes(x=year, y=mismatch.wbtg))+
  geom_point()+
  theme_classic()+
  #geom_line()+
  geom_smooth(method='lm')

#Mean mismatch vs. med_hatch
ggplot(data=pheno,
       aes(x=med_hatch, y=mismatch_nests))+
  geom_point()+
  theme_classic()+
  coord_cartesian(xlim=c(165,200))+
  #geom_line()+
  geom_smooth(method='lm')

#Mean mismatch vs. peakN
ggplot(data=pheno,
       aes(x=peakN, y=mismatch_nests))+
  geom_point()+
  theme_classic()+
  #coord_cartesian(xlim=c(165,200))+
  scale_y_continuous(name="Mismatch moyen\n(Données nidification)")+
  scale_x_continuous(name="Proxy pic d'azote\n(date 50% NDVI)")+
  #geom_line()+
  geom_smooth(method='lm')


ggplot(data=pheno,
       aes(x=peakN, y=med_hatch))+
  geom_point()+
  theme_classic()+
  coord_cartesian(ylim=c(165,200), xlim=c(165,200))+
  geom_abline(intercept=0,slope=1, lty=3)+
  scale_y_continuous(name="Date médiane d'éclosion")+
  scale_x_continuous(name="Proxy pic d'azote\n(date 50% NDVI)")+
  geom_smooth(method='lm')

summary(lm(all.data$N.dat, formula=med_hatch~peakN))
plot(lm(all.data$N.dat, formula=med_hatch~peakN))

fake_N<-rnorm(n=30,mean=190, sd=3)
fake_eclo<-rnorm(n=30, mean=145+fake_N*0.2, sd=1)
fake_ms<-fake_eclo-fake_N

ggplot(data=data.frame(fake_N,fake_eclo),
       aes(x=fake_N, y=fake_ms))+
  geom_point()+ 
  #coord_cartesian(xlim = c(80,120), ylim=c(80,120))+
  geom_smooth(method=lm)

ggplot(data=data.frame(fake_N,fake_eclo),
       aes(x=fake_eclo, y=fake_ms))+
  geom_point()+ 
  #coord_cartesian(xlim = c(80,120), ylim=c(80,120))+
  geom_smooth(method=lm)


coef(lm(fake_ms~fake_N))
coef(lm(fake_ms~fake_eclo))

N_pheno<-lm(data=all.data$N.dat, peakN~year)

summary(N_pheno)

new.data.pheno<-expand_grid(year=1990:2019)

new.data.pheno$fit<-predict(N_pheno, newdata = new.data.pheno, se.fit=T)$fit
new.data.pheno$se<-predict(N_pheno, newdata = new.data.pheno, se.fit=T)$se


diff_peakN<-min(new.data.pheno$fit)-max(new.data.pheno$fit)

plot(lm(data=all.data$N.dat, peakN~year))

