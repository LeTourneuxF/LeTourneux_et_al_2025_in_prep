library(nimble)
library(MCMCvis)
#Function for 'not in'
'%!in%' <- function(x,y)!('%in%'(x,y))
#setwd('~/recherche/these_FL/chap5/juvmismatch/data')


#Function for calculating difference in number of lines between 2 dataframes
diff<-function(x,y){nrow(x)-nrow(y)}


lu<-function(x){length(unique(x))}

#Load data and keep only juvenile birds
all.data<-readRDS(file='./capt_hist_AY_1990_2019_measures_pheno.rds')
data.juv<-all.data$capt.hist.final
data.juv<-data.juv[which(data.juv$ageB=='juv'),]

#Determine position of individuals of known and unknown age
b.age.kwn.vec<-which(is.na(data.juv$age.at.B)==F)  #known ages
b.age.est.vec<-which(is.na(data.juv$age.at.B))     #ages to be estimated

#Randomly sample smaller dataset for testing.
# samp<-c(sample(b.age.kwn.vec,size = 200,replace = F),sample(b.age.est.vec,size = 200,replace = F))
# data.juv<-data.juv[samp,]
# b.age.kwn.vec<-which(is.na(data.juv$age.at.B)==F)  #known ages
# b.age.est.vec<-which(is.na(data.juv$age.at.B))     #ages to be estimated

#Extract date of peak plant quality (date when NDVI value reaches 50% of annual maximum)
phenology<-all.data$N.dat
phenology<-phenology[which(phenology$year>1990),]


#Determine known ages
known_ages <- data.juv[b.age.kwn.vec,]$age.at.B
#Extract length of 9th primary and scale it
prim9_lghts <- data.juv$prim9.B
scaled_prim9_lghts <- as.vector(scale(prim9_lghts))

#Determine mismatch
mismatch.all<-data.juv$mismatch
mismatch.known<-mismatch.all[b.age.kwn.vec]
mismatch.unknown<-mismatch.all[b.age.est.vec]

#Pack data and constants
my.constants <- list(n.wbtg=length(b.age.kwn.vec),
                     n.not.wbtg=length(b.age.est.vec),
                     b.age.kwn.vec=b.age.kwn.vec,
                     b.age.est.vec=b.age.est.vec,
                     n.yrs = (length(unique(data.juv$year))),
                     yr.unk = (data.juv$year[b.age.est.vec])-(min(data.juv$year[b.age.est.vec])-1),
                     yr.kwn = (data.juv$year[b.age.kwn.vec])-(min(data.juv$year[b.age.kwn.vec])-1))

#Data
my.data <- list(age.at.B = known_ages,
                prim9 = scaled_prim9_lghts)

#Initial values
the_inits_dnorm <- function(){list(int_age = runif(1, 0, 10),
                                   beta_prim9 = runif(1, 0, 10),
                                   sd.prim = runif(1,0,4),
                                   sd.year = runif(1,0,4))}


my.parameters.dnorm<-c('beta_prim9','int_age','sd.prim','sd.year','mu.pred','mu')

#Model
age_mod_dnorm<-nimbleCode({
  
  #################### AGE MODEL ######################
  
  #prior on beta 9th primary to determine age
  beta_prim9~dnorm(mean=0,sd=100)
  int_age~dnorm(mean=0,sd=100)
  sd.prim~dunif(0,100)
  sd.year~dunif(0,100)
  
  #Random year intercepts for growth 'curve'
  for(t in 1:n.yrs){
    eps_year[t] ~ dnorm(mean=0, sd=sd.year)
  }
  
  
  for(i in 1:n.wbtg){
    
    # determine relationship between age and 9prim lgth
    mu[i] <- int_age + beta_prim9 * prim9[b.age.kwn.vec[i]] + eps_year[yr.kwn[i]]
    
    age.at.B[i] ~ dnorm(mu[i], sd=sd.prim) #Likelihood
  }#for i in 1:n.wbtg
  
  
  for(i in 1:n.not.wbtg){
    
    #age.at.B.est[i] ~ dnorm(mu.pred[i], sd=sd.prim) # draw age of bird from normal distribution around linear predictor mean 
    
    mu.pred[i]<- int_age + beta_prim9 * prim9[b.age.est.vec[i]] + eps_year[yr.unk[i]]# Linear predictor for age of bird i based on its prim9 lgth
  
  }# for i in 1:n.not.wbtg
  
  
  
  
})


debut=Sys.time()

results.dnorm <- nimbleMCMC(code = age_mod_dnorm, 
                       data = my.data, 
                       inits = the_inits_dnorm,
                       monitors = my.parameters.dnorm, 
                       constants = my.constants,
                       thin = 2,
                       niter = 70000, 
                       nchains = 3,
                       nburnin = 10000)

fin=Sys.time()

est_ages.dnorm<-MCMCsummary(results.dnorm, params = c('mu.pred'))

data.juv$predicted_age<-NA
data.juv$pred_age_UCI<-NA
data.juv$pred_age_LCI<-NA
data.juv$pred_age_Rhat<-NA
data.juv$pred_age_Neff<-NA

data.juv$predicted_age[b.age.est.vec]<-round(est_ages.dnorm$mean)
saveRDS(data.juv, file='./data_juv_w_age_preds1.RDS')

data.juv$pred_age_LCI[b.age.est.vec]<-round(est_ages.dnorm[,3])
data.juv$pred_age_UCI[b.age.est.vec]<-round(est_ages.dnorm[,5])
data.juv$pred_age_Rhat[b.age.est.vec]<-est_ages.dnorm[,6]
data.juv$pred_age_Neff[b.age.est.vec]<-est_ages.dnorm[,7]

#Put all ages in single column
data.juv$all_ages<-NA
data.juv$all_ages[b.age.est.vec]<-data.juv$predicted_age[b.age.est.vec]
data.juv$all_ages[b.age.kwn.vec]<-data.juv$age.at.B[b.age.kwn.vec]


data.juv$mismatch.all<-(data.juv$julian.date.B-data.juv$all_ages)-data.juv$peakN

saveRDS(data.juv, file='~/recherche/these_FL/chap5/juvmismatch/analysis/predict_age_only/data_juv_w_age_preds.RDS')


range(data.juv$all_ages)
par(mfrow=c(1,1))
hist(data.juv$all_ages)

MCMCtrace(results.dnorm,params=c('beta_prim9','int_age','sd.prim','sd.year'),pdf=F,iter = 20000)
MCMCsummary(results.dnorm,params=c('beta_prim9','int_age','sd.prim','sd.year'))



#Reconstruct new dataset
# setwd('~/recherche/these_FL/chap5/juvmismatch/analysis/analyse_reduite_no_mismatch')
# all.data<-readRDS("./capt_hist_AY_1990_2019_measures_pheno.RDS")
# 
# pheno<-all.data$N.dat
# all.data.ad<-all.data$capt.hist.final
# all.data.ad<-all.data.ad[which(all.data.ad$ageB=='ad'),]
# 
# all.data.ad%>%
#   dplyr::select(-c(prim9.B,julian.date.B,age.at.B,WT,med_hatch,mismatch))->all.data.ad
# 
# data.juv%>%
#   dplyr::select(-c(prim9.B,julian.date.B,age.at.B,WT,med_hatch,mismatch, predicted_age,pred_age_UCI,pred_age_LCI,pred_age_Rhat,pred_age_Neff,all_ages))->all.data.juv
# 
# all.data.ad$mismatch.all<-NA
# 
# all.data.new<-bind_rows(all.data.juv,all.data.ad)
# 
# all.data<-list(capt.hist.final=all.data.new,N.dat=pheno)
# 
# 
# saveRDS(all.data,  file='~/recherche/these_FL/chap5/juvmismatch/analysis/predict_age_only/data_reduced_analysis.RDS')






