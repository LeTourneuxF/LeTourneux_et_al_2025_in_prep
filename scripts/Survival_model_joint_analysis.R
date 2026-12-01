#Script_joint_model

# Because of the size of the dataset (58k individuals and 30 occasions), this model rapidly becomes very greedy in RAM 
# and takes long to run. For this reason, there are many attempts throughout at reducing memory use to avoid 
# prohibitive resource needs to run the model, which makes the current code quite complex in some places. 
# Sorry about that =/. Furthermore, as many calculations as possible are done outside of the model code in order 
# to avoid having to perform those at every MCMC iteration. Even with all attempts to reduce memory use, this script 
# was run on a cluster for 3 weeks with a 100GB RAM allocation to generate 100k iterations. Which amounts to
# around 25k posterior samples per chain after thinning once convergence is attained. 
# The script generates a single chain and so must be used in parallel 3 times in order to obtain 3 chains.
library(nimble)
library(nimbleEcology)




# Setup ====

#Some useful functions
#Function for 'not in'
'%!in%' <- function(x,y)!('%in%'(x,y))

#Function for calculating difference in number of lines between 2 dataframes
diff<-function(x,y){nrow(x)-nrow(y)}
lu<-function(x){length(unique(x))}

#Load data
all.data<-readRDS("./capt_hist_AY_1990_2019_measures_pheno.RDS")

#Annual date of peak nitrogen in plants
pheno<-all.data$N.dat




# Data transformations and definition ====

# Compute time of first capture for each individual
get.first <- function(x) min(which(x!=0))
f.all <- apply(all.data$capt.hist.final[2:31], 1, get.first)

#Ientify ID of birds marked on last occasion and remove them as they are not informative for survival analysis
marked.last.occ<-which(f.all==30)
goose.data<-all.data$capt.hist.final[-marked.last.occ,]

#Sample data to test if model runs smoothly on small # of birds before sending to cluster
#################################################################################################################################### #
# goose.wbtgs<-goose.data[which(goose.data$WT==1),][seq(1,2312,length.out=1000),]
# table(goose.wbtgs$year)
# 
# goose.data<-goose.data[seq(1,nrow(goose.data), length.out=1000),]
# 
# goose.data<-rbind(goose.wbtgs,goose.data)
#################################################################################################################################### #


#Capture history
CH<-goose.data[,2:31]

#Determine occasion of marking for each individual
get.first <- function(x) min(which(x!=0))
f <- as.vector(apply(CH, 1, get.first))


#Number of individuals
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

#Get mismatch from each individual
ind.mismatch<-goose.data$mismatch[which(age==1)]

#Get ID of individuals for whom mismatch is known and unknown
ID.ms.kwn <- which(goose.data$WT==1)
ID.ms.unk<-c(which(goose.data$WT==0),ad) #includes adults, no mismatch information


# Recode CH matrix: note, a 0 is not allowed!
# 1 = alive and in study are, 2 = recovered dead, 3 = not seen or recovered
rCH <- CH # Recoded CH
rCH[rCH==0] <- 3


#Compute mean annual mismatch from individuals whose mismatch is known
average_yearly_mismatch<-rep(NA, times=max(unique(f)))
for(t in 1:max(f)){
  
  #Get ID of individuals banded in year t
  ID_yr_t<-which(f[ID.ms.kwn]==t)
  
  #Compute mismatch for individuals banded in year t
  average_yearly_mismatch[t]<-mean(ind.mismatch[ID.ms.kwn][ID_yr_t])
  
}

#No webtags in 1990, and no primaries measured, impossible to estimate juvenile survival in that year with mismatch effect. Associate mean mismatch overall to 1990 and make no predictions of survival for that year
average_yearly_mismatch[1]<-mean(average_yearly_mismatch[2:max(unique(f))])


#Discretize mismatch values
#This is done to save on memory as transision matrix slices can then be indexed by mismatch values (and even then reduced to 11 classes) rather than by individual to accomodate for this individual covariate
#We pull a trick below to still analyze the mismatch as a continuous covariate eventhough it has been discretized
#Define a mean and sd of mismatch for scaling later based on known mismatch values
scale.ms.mean<-mean(goose.data$mismatch, na.rm=T) #mean=10.9
scale.ms.sd<-sd(goose.data$mismatch, na.rm=T) #sd=5.9

#Create range of potential mismatch values (well beyond the observed values so that the model does not crash when age is estimated at extreme values)
pot.ms.vals<-seq(from=-35, to=75)

#Scale those potential mismatch values with scaling parameters defined above 
scaled.pot.ms<-(pot.ms.vals-scale.ms.mean)/scale.ms.sd

#Create index for each of those values (take -35 to 75 to be turned into 1 to 111)
index.ms.values<-pot.ms.vals-min(pot.ms.vals)+1

#Create vector to classify individual mismatch values (ranging from -35 to 75) into bins of 3 days
ms.class.vec<-rep(NA, times=length(scaled.pot.ms))

#First 30 values only present to accommodate extreme age estimations (rare)
ms.class.vec[1:30]<-1

#True potential mismatch values
range.possible.mismatch<-c(-5:33)

#Reclassify those in bins of 3-5 days
df.range.possible.mismatch<- data.frame(real.values=range.possible.mismatch,
                                        reclass=c(2,2,2,2,3,3,3,4,4,4,4,5,5,5,5,6,6,6,6,7,7,7,7,7,8,8,8,8,8,9,9,9,9,9,10,10,10,10,10))
ms.class.vec[which(pot.ms.vals %in% range.possible.mismatch)]<-df.range.possible.mismatch$reclass

#Last values also present to accommodate extreme values estimated
ms.class.vec[(which(pot.ms.vals == max(range.possible.mismatch))+1):length(ms.class.vec)]<-11

#Compute mean of scaled ms value for each mismatch bin (this will be used as the covariate value in the model, effectively making it a continuous covariate except it can only take on 11 values)
info.bin.ms<-data.frame(real.ms=pot.ms.vals,scaled_ms=scaled.pot.ms, reclass.val=ms.class.vec)

average.bin.ms.scaled<-rep(NA, times=length(unique(ms.class.vec)))

for(i in unique(ms.class.vec)){
  average.bin.ms.scaled[i]<-mean(info.bin.ms$scaled_ms[which(info.bin.ms$reclass.val==i)])
}

# mean of mcmc samples for mismatch values >33 = 36, so we use scaled value of mismatch = 36 to plug in for all mismatches >33
# Similarly, we use mismatch for -7 for all mismatch values < -5
average.bin.ms.scaled[c(1,11)]<-c(-3.10,3.77)


#Make sure all potential values correspond to an index
length(index.ms.values)==length(scaled.pot.ms)

#Compute vector of scaled mismatch values to be predicted on for each year
range.mismatch.yr<-seq(from=(min(ind.mismatch[ID.ms.kwn])-scale.ms.mean)/scale.ms.sd, 
                       to=(max(ind.mismatch[ID.ms.kwn])-scale.ms.mean)/scale.ms.sd, 
                       length.out=100)

#Scale dates of peak nitrogen
pheno$peakN_scaled<-((pheno$peakN-mean(pheno$peakN))/sd(pheno$peakN))

#Define some vectors of ranges of mismatch to make some predictions at the end of the model code

#When phenology is early
range.mismatch.pheno.early<-seq(from=(range(goose.data[which(goose.data$peakN<176),]$mismatch, na.rm=T)[1]-scale.ms.mean)/scale.ms.sd, 
                            to=(range(goose.data[which(goose.data$peakN<176),]$mismatch, na.rm=T)[2]-scale.ms.mean)/scale.ms.sd, 
                            length.out=15)
#When phenology is average
range.mismatch.pheno.med<-seq(from=(range(goose.data[which(goose.data$peakN%in%c(176:181)),]$mismatch, na.rm=T)[1]-scale.ms.mean)/scale.ms.sd, 
                            to=(range(goose.data[which(goose.data$peakN%in%c(176:181)),]$mismatch, na.rm=T)[2]-scale.ms.mean)/scale.ms.sd, 
                            length.out=15)
#When phenology is late
range.mismatch.pheno.late<-seq(from=(range(goose.data[which(goose.data$peakN>181),]$mismatch, na.rm=T)[1]-scale.ms.mean)/scale.ms.sd, 
                            to=(range(goose.data[which(goose.data$peakN>181),]$mismatch, na.rm=T)[2]-scale.ms.mean)/scale.ms.sd, 
                            length.out=15)

#Scales values of date of peak plant quality for early, average and late phenology
scaled.pN.early=(mean(goose.data[which(goose.data$peakN<176),]$peakN)-mean(pheno$peakN))/sd(pheno$peakN)
scaled.pN.med=(mean(goose.data[which(goose.data$peakN%in%c(176:181)),]$peakN)-mean(pheno$peakN))/sd(pheno$peakN)
scaled.pN.late=(mean(goose.data[which(goose.data$peakN>181),]$peakN)-mean(pheno$peakN))/sd(pheno$peakN)

#Index for gamma matrix, where all adult individuals share the same transition matrix slice for a given time (to reduce model size and memory use)
gi.ad<-length(unique(ms.class.vec))+1

#Indices for known and unknown ages of juveniles ONLY
#This works because the dataset is all juveniles on top and all adults on the bottom
b.age.kwn.vec<-which(goose.data$WT==1)
b.age.unk.vec<-which(goose.data$WT==0)

#Data
known_ages <- goose.data$age.at.B[b.age.kwn.vec]

#Length of primary for juveniles
prim9_lghts <- goose.data$prim9.B[juv]
#Scale length of primaries
scaled_prim9_lghts <- as.vector(scale(prim9_lghts))

#Extract mismatch value for juveniles of known age
mismatch.known<-ind.mismatch[ID.ms.kwn]


#List of year of marking for mean mismatch calculation within model
juv.list<-list()

for(i in 1:(n.occasions-1)){
  juv.list[[i]]<-which(f[juv]==i)
}

#Generate matrix with ID of juveniles marked each year
juv.f.indices<-array(dim=c(max(table(goose.data[which(goose.data$ageB=='juv'),]$year)),n.occasions-1))
n.juv.marked.yr<-rep(NA, times=n.occasions-1)
for(t in 2:(n.occasions-1)){
  
  juv.f.indices[1:length(juv.list[[t]]),t]<-juv.list[[t]]
  n.juv.marked.yr[t]<-length(juv.list[[t]])
  
}







# Joint analysis model ====
joint_mismatch_surv_analysis_optz<-nimbleCode({
  
  #This joint analysis estimates juvenile age from their 9th primary feather length, and uses these predictions to
  #calculate the mismatch of every bird which is then used as a covariate in the survival analysis.
  
  
  
  ############################################################################################# #
  ########################################### AGE MODEL  ###################################### 
  ############################################################################################# #
  
  #This part of the model estimates the relationship between length of the 9th primary feather and age in birds 
  #of known age (section 1), and uses it to predict the age of juveniles of unknown age for whom the 9th primary
  #feather was measured (section 2).
  

  
  ############ Section 1: USE WEBTAGGED BIRDS TO DETERMINE AGE ~ 9TH PRIM RELATIONSHIP ##################
  #prior on beta 9th primary to determine age
  beta_prim9~dunif(0,50)
  int_age~dunif(0,50)
  sd.prim~dunif(0,5)
  sd.year.prim~dunif(0,5)
  
  #Random year intercepts for growth 'curve'
  for(t in 2:n.yrs){
    eps.ageB.t[t] ~ dnorm(mean=0, sd=sd.year.prim)
  }
  
      #Because no webtags put in 1990, impossible to estimate random intercept of that year for effect of 9prim on age, put 0 (mean)
      eps.ageB.t[1]<-0
      
  for(i in 1:n.wbtg){
    
    #Determine relationship between age and 9prim lgth
    mu[i] <- int_age + beta_prim9 * prim9[b.age.kwn.vec[i]] + eps.ageB.t[yr.kwn[i]] #Linear predictor
    
    age.at.B[i] ~ dnorm(mu[i], sd=sd.prim) #Likelihood
    
    #Calculate mismatch between known age and peak nitrogen in year of marking
    #Mismatch class (ms0) becomes an index later so must be >0 (-min.ms+1). This is transformed back below before saving.
    ms0[b.age.kwn.vec[i]]<- mismatch.known[i] - min.ms + 1

  }
  
  
  ############ Section 2: USE AGE ~ 9TH PRIM RELATIONSHIP TO PREDICT JUVENILE AGE FOR BIRDS OF UNKNOWN AGE ##################
  
  for(i in 1:n.not.wbtg){
    
    mu.pred[i]<- int_age + beta_prim9 * prim9[b.age.unk.vec[i]] + eps.ageB.t[yr.unk[i]]# Linear predictor for age of bird i based on its prim9 lgth
    
    age.at.B.est[i] ~ dnorm(mu.pred[i], sd=sd.prim) # draw age of bird from normal distribution around linear predictor mean 
    
    #calculate mismatch between predicted age and date of peak plant quality in year of marking
    #Mismatch class becomes an index later so must be >0 (-min.ms+1). This is transformed back below before saving.
    ms0[b.age.unk.vec[i]] <- round((julian_date_B_unk[i]-age.at.B.est[i]) - peakN[yr.unk[i]]) - min.ms + 1
  
  }
  
  for(i in 1:n.juv){
    ms.class[i]<-ms.class.vec[ms0[i]]  # Classify mismatch in reduced number of classes
  }
  

      
      
      
      
      
      
  ############################################################################################# #
  ########################################## SURVIVAL MODEL  #################################### 
  ############################################################################################# #
  
  # ----------------------------------------------- -
  # Parameters:
      #Survival probabilities
      # Sa:           true annual adult survival probability
      # Sj:           true annual juvenile survival probability
      # phiA          intercept of adult survival
      # phiJ          intercept of juvenile survival
      
      # beta.hunt.ad  effect of hunting regulation changes on adult survival
      # beta.hunt.juv effect of hunting regulation changes on juvenile survival
      # beta.ms       effect of mismatch on juvenile survival
      # beta.peakN    effect of annual date of peak plant quality on juvenile survival
      
      #Encounter probabilities  
      # r.ad:         adult recovery probability
      # r.juv:        juvenile recovery probability
      # int.r.ad      intercept adult recovery probability
      # int.r.juv     intercept juvenile recovery probability
            
      # p.high.m:     recapture probability for males in high capturability heterogeneity group
      # p.high.f:     recapture probability for females in high capturability heterogeneity group
      # p.low.m:      recapture probability for males in low capturability heterogeneity group
      # p.low.f:      recapture probability for females in low capturability heterogeneity group
         
      # beta.p.L      effect of being in low encounterability group for recapture probability
      # beta.p.f      effect of sex (female) on recapture probability
      
      #Random effects 
      # eps.phiA.t:   random year intercepts for juvenile survival probability
      # eps.phiJ.t:   random year intercepts for juvenile survival probability
      # eps.r.t.ad:   random year intercepts for adult recovery probability
      # eps.r.t.juv:  random year intercepts for juvenile recovery probability
      # eps.p.t :     random year intercepts for recapture probability
      
      # sigma.phiA    Variance of random year intercepts for adult survival 
      # sigma.phiJ    Variance of random year intercepts for juvenile survival 
      # sigma.p       Variance of random year intercepts for recapture probability
      # sigma.r.ad    Variance of random year intercepts for adult recovery probability 
      # sigma.r.juv   Variance of random year intercepts for juvenile recovery probability 
      
      #Heterogeneity mixture (all the following parameters are sex-dependent)
      # paH           Probability of adults belonging to high recapture probability state (sex-dependent)
      # paE           Probability of adults belonging to Alive, Emigrated state (sex-dependent)
      # pjH           Probability of surviving juveniles to transition to high recapture probability state (s)
      # pjL           Probability of surviving juveniles to transition to low recapture probability state
      # pjE           Probability of surviving juveniles to transition to emigrated state 
      # lpjH          Logit of pjH
      # lpjE          Logit of pjE

  # ----------------------------------------------- -
  # States (S):
      # 1 alive young
      # 2 alive adult high recapture probability
      # 3 alive adult low recapture probability encounterabilitu
      # 4 alive adult emigrated (p=0)
      # 5 recently dead and recovered
      # 6 recently dead, but not recovered, or dead (absorbing)
  
  # Events (E):
      # 1 recaptured alive
      # 2 recovered dead
      # 3 not encountered 
  # ----------------------------------------------- -
  
  
      
      
      
      
  ########################################################## #
  ###################  Linear predictors  ####################
  ########################################################## #
  
  
  ##### Adult survival
      
  #First period: no beta.hunt
  for (t in 1:end.occasion.p1){
      logit(Sa[t]) <- phi.A + eps.phiA.t[t]
  }
  
  #2nd (and/or 3rd) periods: go from last occasion of first period +1 until end of dataset
  for (t in (end.occasion.p1+1):(n.occasions-1)){
    logit(Sa[t]) <- phi.A + eps.phiA.t[t] + beta.hunt.ad[hunt[t]]
  }
      
  
  ##### Juvenile survival 
  
  #Index juvenile survival by mismatch class rather than by individual to save memory
  for(c in 1:n.ms.class){
    
    #First period: no beta.hunt
    for (t in 1:end.occasion.p1){
      logit(Sj[c,t])<- phi.J + beta.ms * mismatch.scaled[c] + beta.peakN * scaled.peakN[t] + eps.phiJ.t[t]
    }#for (t in 1:end.occasion.p1)
    
    
    #2nd (and/or 3rd) periods: go from last occasion of first period +1 until end of dataset
    for (t in (end.occasion.p1+1):(n.occasions-1)){
      logit(Sj[c,t])<- phi.J + beta.ms * mismatch.scaled[c] + beta.hunt.juv[hunt[t]] + beta.peakN * scaled.peakN[t] + eps.phiJ.t[t]
    }#for (t in (end.occasion.p1+1):(n.occasions-1))
  
  }#for(c in 1:n.ms.class){
  
      
  #### Encounter probabilities 
  for (t in 2:n.occasions){
    
    #Recapture probability (here variable through time (random effect))
    logit(p.high.m[t]) <- int.p + eps.p.t[t]              # P.cap for males
    logit(p.high.f[t]) <- int.p + eps.p.t[t] + beta.p.f   # P.cap for females
    
    #Parameterization to constrain p.low<p.high: beta.p.L on [0-1] scale
    p.low.m[t] <- p.high.m[t] * beta.p.L 
    p.low.f[t] <- p.high.f[t] * beta.p.L
    
    #Recovery probability 
    logit(r.ad[t])  <- int.r.ad  + eps.r.t.ad[t]  
    logit(r.juv[t])  <- int.r.juv  + eps.r.t.juv[t]  
    
  }#for (t in 2:n.occasions)
  
      
      
      
      
      
      
  ########################################################## #
  #####################  Priors  #############################
  ########################################################## #
  
  
  ## heterogeneity parameters (all are sex-dependent) ##
  for(s in 1:n.sex){
    paH[s] ~ dunif(0,1) #Probability of being in high observability group for adults
    paE[s] ~ dunif(0,1) #Probability of emigrating for adults
    
    #Juveniles 
    lpjH[s] ~ dnorm(0, sd = 1.6) #High-p
    lpjE[s] ~ dnorm(0, sd = 1.6) #Emigration
    
    # constrain the probabilities of transitionning to high/emigrated adult group, such that their sum is < 1
    pjH[s] <- exp(lpjH[s]) / (1 + exp(lpjH[s]) + exp(lpjE[s])) #High-p
    pjE[s] <- exp(lpjE[s]) / (1 + exp(lpjH[s]) + exp(lpjE[s])) #Emigration
    pjL[s] <- 1 - pjH[s] - pjE[s]             #Low-p, constrain so that sum with pjH and pjE = 1
  
  }#for (s in 1:sex)
  
  #Betas
  beta.p.L ~ dunif(0,1)          #effect of heterogeneity on recapture probability, constrained between 0 and 1 so that p.low<p.high
  beta.p.f ~ dnorm(0,sd=1.6)     #effect of sex (female) on recapture probability
  beta.peakN ~ dnorm (0,sd=1.6)  #effect of annual date of peak plant quality on juvenile survival probability
  beta.ms ~ dnorm(0, sd=1.6)     #effect of individual mismatch on juvenile survival probability
  
  #Effect of changes in hunting regulations (by grouping occasions into 3 periods)
  for(ph in 1:n.phunt){
    beta.hunt.ad[ph] ~ dnorm(0, sd=1.6)  #effect of period of hunting regulation changes on adult survival probability
    beta.hunt.juv[ph] ~ dnorm(0, sd=1.6) #effect of period of hunting regulation changes on juvenile survival probability
  }#for(ph in 1:n.phunt)
  
  #Intercepts 
  phi.A ~ dnorm(0, sd=1.6)      # Intercept adult survival probability
  phi.J ~ dnorm(0, sd=1.6)      # Intercept juvenile survival probability
      
  int.p ~ dnorm (0, sd=1.6)     # Intercept recapture probability
   
  int.r.ad ~ dnorm(0, sd=1.6)   # Intercept adult recovery probability
  int.r.juv ~ dnorm(0, sd=1.6)  # Intercept juvenile recovery probability
  
  
  #Random time intercepts
  for(t in 2:n.occasions){
    eps.phiA.t[t-1] ~ dnorm (0, sd=sigma.phiA)    # Year random intercepts adult survival probability
    eps.phiJ.t[t-1] ~ dnorm (0, sd=sigma.phiJ)    # Year random intercepts juvenile survival probability
    
    eps.p.t[t] ~ dnorm (0, sd=sigma.p)            # Year random intercepts recapture probability
    
    eps.r.t.ad[t] ~ dnorm (0, sd=sigma.r.ad)      # Year random intercepts adult recovery probability 
    eps.r.t.juv[t] ~ dnorm (0, sd=sigma.r.juv)    # Year random intercepts juvenile recovery probability 
    
  }#for(t in 2:n.occasions)
  
  #Standard deviations for random time intercepts
  sigma.phiA ~ dunif(0,5)       # SD adult survival random time intercept
  sigma.phiJ ~ dunif(0,5)       # SD juvenile survival random time intercept
  
  sigma.p ~ dunif(0,5)          # SD recapture random time intercept
  
  sigma.r.ad ~ dunif(0,5)       # SD adult recovery random time intercept
  sigma.r.juv ~ dunif(0,5)      # SD juvenile recovery random time intercept
  
  ########################################################## #
  ####################  MODEL MATRICES  ######################
  ########################################################## #
  
  ###################  Initial states matrix  ######################
  for(s in 1:n.sex){
  
  #Juveniles
  delta[1,1,s] <- 1            #Probability of being young upon first capture = 1 for juv
  delta[1,2,s] <- 0            #Probability of being adult high-p upon first capture = 0 for juv
  delta[1,3,s] <- 0            #Probability of being adult low-p upon first capture = 0 for juv
  delta[1,4,s] <- 0            #Probability of being adult emigrated upon first capture = 0 for juv
  delta[1,5,s] <- 0            #Probability of being newly dead first capture = 0
  delta[1,6,s] <- 0            #Probability of being dead first capture = 0
  
  #Adults
  delta[2,1,s] <- 0           #Probability of being young upon first capture = 0 for adults
  delta[2,2,s] <- paH[s]      #Probability of being adult high-p upon first capture
  delta[2,3,s] <- 1-paH[s]    #Probability of being adult low-p upon first capture
  delta[2,4,s] <- 0           #Probability of being adult emigrated upon first capture = 0
  delta[2,5,s] <- 0           #Probability of being newly dead first capture = 0
  delta[2,6,s] <- 0           #Probability of being dead first capture = 0
  }
  
  
  
  
  
  ###################  Transition matrix  #########################
 
# We specified the (same) transition matrix separately for juveniles and adults because it does not need to be indexed
# by mismatch classes for the latter group, which will save memory usage and possible computing time.
  
# The reason this matrix is indexed by mismatch class is that we can save on memory compared to if we indexed it by  
# individual, which would be needed to associate each individual's mismatch value to the linear predictor. Because we've classified mismatch
# in distinct classes, we only need a few matrix slices (1 per mismatch class) to estimate the mismatch effect, rather than
# having 1 slice per individual (28 000 slices) containing the same information across mismatch values. The proper matrix slice
# is associated to each individual based on its mismatch below when we define the likelihood of individual capture 
# histories.
  
  #Juveniles
  
  for(c in 1:n.ms.class){ #Indexing by classes of mismatch rather than by individual to save memory and computing time
    for(s in 1:n.sex){
      for(t in 1:n.occasions-1){
        #S1: Alive young
        gamma[1,1,c,t,s] <- 0                            #Never stays alive young
        gamma[1,2,c,t,s] <- Sj[c,t] * pjH[s]             #Can survive and become high-p adult
        gamma[1,3,c,t,s] <- Sj[c,t] * pjL[s]             #Can survive and become low-p adult
        gamma[1,4,c,t,s] <- Sj[c,t] * pjE[s]             #Can survive and emigrate
        gamma[1,5,c,t,s] <- (1-Sj[c,t]) *r.juv[t+1]      #Can die and be recovered
        gamma[1,6,c,t,s] <- (1-Sj[c,t]) *(1-r.juv[t+1])  #Can die and not be recovered
        
        #S2: Alive adult (high-p)
        gamma[2,1,c,t,s] <- 0                            #Never becomes alive young
        gamma[2,2,c,t,s] <- Sa[t] * (1-paE[s])           #Survival (stays high-p)
        gamma[2,3,c,t,s] <- 0                            #Survival (no tr. to low-p)
        gamma[2,4,c,t,s] <- Sa[t] * paE[s]               #Survival (no emigration for ad)
        gamma[2,5,c,t,s] <- (1-Sa[t]) *r.ad[t+1]         #Can die and be recovered
        gamma[2,6,c,t,s] <- (1-Sa[t]) *(1-r.ad[t+1])     #Can die and not be recovered
        
        #S3: Alive adult (low-p)
        gamma[3,1,c,t,s] <- 0                            #Never becomes alive young
        gamma[3,2,c,t,s] <- 0                            #Survival (no tr. to high-p)
        gamma[3,3,c,t,s] <- Sa[t] * (1-paE[s])           #Survival (stays low-p)
        gamma[3,4,c,t,s] <- Sa[t] * paE[s]               #Survival (no emigration for ad)
        gamma[3,5,c,t,s] <- (1-Sa[t]) *r.ad[t+1]         #Can die and be recovered
        gamma[3,6,c,t,s] <- (1-Sa[t]) *(1-r.ad[t+1])     #Can die and not be recovered
        
        #S4: Alive adult (emigrated)
        gamma[4,1,c,t,s] <- 0                            #Never becomes alive young
        gamma[4,2,c,t,s] <- 0                            #Survival (no tr. to high-p)
        gamma[4,3,c,t,s] <- 0                            #Survival (no tr. to low-p)
        gamma[4,4,c,t,s] <- Sa[t]                        #Survival (stays emigrated)
        gamma[4,5,c,t,s] <- (1-Sa[t]) *r.ad[t+1]         #Can die and be recovered
        gamma[4,6,c,t,s] <- (1-Sa[t]) *(1-r.ad[t+1])     #Can die and not be recovered
        
        #S5: Newly dead (all ages)
        gamma[5,1,c,t,s] <- 0
        gamma[5,2,c,t,s] <- 0
        gamma[5,3,c,t,s] <- 0
        gamma[5,4,c,t,s] <- 0
        gamma[5,5,c,t,s] <- 0
        gamma[5,6,c,t,s] <- 1
        
        #S6: "Old" dead (all ages)
        gamma[6,1,c,t,s] <- 0
        gamma[6,2,c,t,s] <- 0
        gamma[6,3,c,t,s] <- 0
        gamma[6,4,c,t,s] <- 0
        gamma[6,5,c,t,s] <- 0
        gamma[6,6,c,t,s] <- 1
        
      }# for t in n.occasions-1
    }#for s in 1:n.sex
  }# for c in ms.classes
  
  
  
  #Adults
  
  #For adults, only need to index gamma by time and sex but not mismatch class since they share the same matrix slice for a given time step (no individual covariates for AD)
  #gi.ad takes the value of number of mismatch classes +1,
  for(s in 1:n.sex){
    for (t in 1:(n.occasions-1)){
      
      #S1: Alive young
      gamma[1,1,gi.ad,t,s] <- 0                      #Adults are never in alive young
      gamma[1,2,gi.ad,t,s] <- 0                      #No juvenile survival for adult birds  
      gamma[1,3,gi.ad,t,s] <- 0                      #No juvenile survival for adult birds  
      gamma[1,4,gi.ad,t,s] <- 0                      #No juvenile survival for adult birds  
      gamma[1,5,gi.ad,t,s] <- 0                      #No juvenile survival for adult birds  
      gamma[1,6,gi.ad,t,s] <- 0                      #No juvenile survival for adult birds  
      
      #S2: Alive adult (high-p)
      gamma[2,1,gi.ad,t,s] <- 0                        #Adults never become alive young
      gamma[2,2,gi.ad,t,s] <- Sa[t] * (1-paE[s])       #Survival and no emigration
      gamma[2,3,gi.ad,t,s] <- 0                        #Survival (no tr. to low-p)
      gamma[2,4,gi.ad,t,s] <- Sa[t] * paE[s]           #Survival and emigration
      gamma[2,5,gi.ad,t,s] <- (1-Sa[t]) *r.ad[t+1]     #Can die and be recovered 
      gamma[2,6,gi.ad,t,s] <- (1-Sa[t]) *(1-r.ad[t+1]) #Can die and not be recovered 
      
      #S3: Alive adult (low-p)
      gamma[3,1,gi.ad,t,s] <- 0                        #Adults never become alive young
      gamma[3,2,gi.ad,t,s] <- 0                        #Survival (no tr. to high-p) = 0
      gamma[3,3,gi.ad,t,s] <- Sa[t] * (1-paE[s])       #Survival and no emigration 
      gamma[3,4,gi.ad,t,s] <- Sa[t] * paE[s]           #Survival and emigration
      gamma[3,5,gi.ad,t,s] <- (1-Sa[t]) *r.ad[t+1]     #Can die and be recovered 
      gamma[3,6,gi.ad,t,s] <- (1-Sa[t]) *(1-r.ad[t+1]) #Can die and not be recovered 
      
      #S4: Alive adult (emigrated)
      gamma[4,1,gi.ad,t,s] <- 0                        #Adults never become alive young =0
      gamma[4,2,gi.ad,t,s] <- 0                        #Emigrated birds cannot come back =0
      gamma[4,3,gi.ad,t,s] <- 0                        #Emigrated birds cannot come back =0
      gamma[4,4,gi.ad,t,s] <- Sa[t]                    #Survival and stays emigrated 
      gamma[4,5,gi.ad,t,s] <- (1-Sa[t]) * r.ad[t+1]     #Can die and be recovered 
      gamma[4,6,gi.ad,t,s] <- (1-Sa[t]) * (1-r.ad[t+1]) #Can die and not be recovered 
      
      #S5: Newly dead (all ages)
      gamma[5,1,gi.ad,t,s] <- 0
      gamma[5,2,gi.ad,t,s] <- 0
      gamma[5,3,gi.ad,t,s] <- 0
      gamma[5,4,gi.ad,t,s] <- 0
      gamma[5,5,gi.ad,t,s] <- 0
      gamma[5,6,gi.ad,t,s] <- 1
      
      #S6: "Old" dead (all ages)
      gamma[6,1,gi.ad,t,s] <- 0
      gamma[6,2,gi.ad,t,s] <- 0
      gamma[6,3,gi.ad,t,s] <- 0
      gamma[6,4,gi.ad,t,s] <- 0
      gamma[6,5,gi.ad,t,s] <- 0
      gamma[6,6,gi.ad,t,s] <- 1
      
    }# for (t in f[i]:(n.occasions-1))
  }#for (s in 1:n.sex)
  
  
  
  ###################  Events matrix  #########################
  
  #Events with capture probability for males first and females 2nd
  for(m in 1:n.occasions){ 
    # In this model, omega is indexed by marking occasion (3rd dim), time (4th dim) and sex (5th dim).
    # This allows to reduce the number of slices for which that matrix is defined, and thus its memory requirements. 
    # We need a separate dimension for initial capture occasion in order to set capture probability to 1 for 
    # the first capture. This way accounting for time and setting initial capture probability to 1 requires 
    # n.occasions * n.occasions (900) matrix slices rather than n.occasions * n.ind slices (1.5 million)
    # This can be done because all individuals of the same sex marked in the same occasion share 
    # the same capture and recovery probabilities
    
    # Right below, outside of the t loop, occasion = m = marking occasion, and capture probability is set to 1 while
    # all other encounter probabilities are set to 0 
    
    
    #Omega dimensions: [state, event, marking occasion, occasion, sex]
    
    #Alive young observed as young first capture
    omega[1,1,m,m,1] <- 1  
    omega[1,2,m,m,1] <- 0
    omega[1,3,m,m,1] <- 0  
    
    #Alive and adult high p observed on first capture
    omega[2,1,m,m,1] <- 1
    omega[2,2,m,m,1] <- 0
    omega[2,3,m,m,1] <- 0
    
    #Alive and adult low p observed on first capture
    omega[3,1,m,m,1] <- 1
    omega[3,2,m,m,1] <- 0
    omega[3,3,m,m,1] <- 0
    
    #Alive and emigrated impossible on first capture
    omega[4,1,m,m,1] <- 1 #This could be zero as well
    omega[4,2,m,m,1] <- 0
    omega[4,3,m,m,1] <- 0
    
    #Newly dead impossible on first capture
    omega[5,1,m,m,1] <- 0
    omega[5,2,m,m,1] <- 0 
    omega[5,3,m,m,1] <- 0 
    
    #Dead impossible on first capture
    omega[6,1,m,m,1] <- 0
    omega[6,2,m,m,1] <- 0 
    omega[6,3,m,m,1] <- 0 
    
    
    for (t in (m+1):n.occasions){
      # Define probabilities of E(t) given S(t)
      
      #Alive young never observed as young beyond 1st capture (i.e. m+1:n.occasions), as all surviving young become adults at m+1
      omega[1,1,m,t,1] <- 0  
      omega[1,2,m,t,1] <- 0
      omega[1,3,m,t,1] <- 1  
      
      #Alive adult high.p can be observed 
      omega[2,1,m,t,1] <- p.high.m[t]
      omega[2,2,m,t,1] <- 0
      omega[2,3,m,t,1] <- 1 - p.high.m[t]
      
      #Alive and adult low p can be observed 
      omega[3,1,m,t,1] <- p.low.m[t]
      omega[3,2,m,t,1] <- 0
      omega[3,3,m,t,1] <- 1 - p.low.m[t]
      
      #Alive and adult emigrated p = 0
      omega[4,1,m,t,1] <- 0
      omega[4,2,m,t,1] <- 0
      omega[4,3,m,t,1] <- 1
      
      #Newly dead (recovery probability coded in transition matrix)
      omega[5,1,m,t,1] <- 0
      omega[5,2,m,t,1] <- 1
      omega[5,3,m,t,1] <- 0
      
      #Dead (always non-encountered)
      omega[6,1,m,t,1] <- 0
      omega[6,2,m,t,1] <- 0
      omega[6,3,m,t,1] <- 1
      
      
      
    } # for t in (f[i]+1):(n.occasions)
  }#for m in 1:n.occasions
  
  #Below we use the same code to define omega for females 
  for(m in 1:n.occasions){ 
    #Omega dimensions: [state, event, marking occasion, occasion, sex]
    #Alive young observed as young first capture
    omega[1,1,m,m,2] <- 1  
    omega[1,2,m,m,2] <- 0
    omega[1,3,m,m,2] <- 0  
    
    #Alive and adult observed on first capture
    omega[2,1,m,m,2] <- 1
    omega[2,2,m,m,2] <- 0
    omega[2,3,m,m,2] <- 0
    
    #Alive and adult observed on first capture
    omega[3,1,m,m,2] <- 1
    omega[3,2,m,m,2] <- 0
    omega[3,3,m,m,2] <- 0
    
    #Alive and emigrated impossible on first capture
    omega[4,1,m,m,2] <- 0
    omega[4,2,m,m,2] <- 0
    omega[4,3,m,m,2] <- 0
    
    #Newly dead impossible on first capture
    omega[5,1,m,m,2] <- 0
    omega[5,2,m,m,2] <- 0 
    omega[5,3,m,m,2] <- 0 
    
    #Dead impossible on first capture
    omega[6,1,m,m,2] <- 0
    omega[6,2,m,m,2] <- 0 
    omega[6,3,m,m,2] <- 0 
    
    for (t in (m+1):n.occasions){
      # Define probabilities of E(t) given S(t)
      
      #Alive young never observed as young beyond 1st capture
      omega[1,1,m,t,2] <- 0  
      omega[1,2,m,t,2] <- 0
      omega[1,3,m,t,2] <- 1  
      
      #Alive adult high p can be observed 
      omega[2,1,m,t,2] <- p.high.f[t]
      omega[2,2,m,t,2] <- 0
      omega[2,3,m,t,2] <- 1 - p.high.f[t]
      
      #Alive and adult low p can be observed
      omega[3,1,m,t,2] <- p.low.f[t]
      omega[3,2,m,t,2] <- 0
      omega[3,3,m,t,2] <- 1 - p.low.f[t]
      
      #Alive and adult emigrated p = 0
      omega[4,1,m,t,2] <- 0
      omega[4,2,m,t,2] <- 0
      omega[4,3,m,t,2] <- 1
      
      #Newly dead (recovery probability coded in transition matrix)
      omega[5,1,m,t,2] <- 0
      omega[5,2,m,t,2] <- 1
      omega[5,3,m,t,2] <- 0
      
      #Dead, always non-encountered
      omega[6,1,m,t,2] <- 0
      omega[6,2,m,t,2] <- 0
      omega[6,3,m,t,2] <- 1
      
      
      
    } # for t in (f[i]+1):(n.occasions)
  }#for m in 1:n.occasions
  
  # ms.class contains individual mismatch classes for each juvenile to be linked with the proper transition matrix slice. 
  # Birds marked as adults all have the same value because they all share the same matrix slice with no mismatch class included
  ms.class[(n.juv+1):nind]<-gi.ad
  
  ########################################################## #
  ####################### LIKELIHOOD #########################
  ########################################################## #
  
  
  # Likelihood
  for (i in 1:nind) {
    
    y[i, f[i]:n.occasions] ~ dDHMMo(init = delta[age[i],1:6,sex[i]], 
                                    probTrans = gamma[1:6,1:6,ms.class[i],f[i]:(n.occasions-1),sex[i]],
                                    probObs = omega[1:6,1:3,f[i],f[i]:n.occasions,sex[i]],
                                    len = length(f[i]:n.occasions),
                                    checkRowSums = 0) 
    
  }

  
  
  
  
  
  
  ################ Derived quantities ####################
    
  #Derived quantity: average survival for each hunting regulation period
  Sa.mean.p1 <- mean(Sa[1:end.occasion.p1])
  Sj.mean.p1 <- mean(Sj.t[2:end.occasion.p1])
  
  Sa.mean.p2 <- mean(Sa[(end.occasion.p1+1):end.occasion.p2])
  Sj.mean.p2 <- mean(Sj.t[(end.occasion.p1+1):end.occasion.p2])
  
  Sa.mean.p3 <- mean(Sa[(end.occasion.p2+1):(n.occasions-1)])
  Sj.mean.p3 <- mean(Sj.t[(end.occasion.p2+1):(n.occasions-1)])
  
  #Calculate survival for each year based on average mismatch, including estimated mismatch values
  
  #First compute mean annual mismatch values, including for birds whose age and mismatch is estimated from their 9th primary length
  for(t in 2:(n.occasions-1)){
  
  mean_ms_all[t]<- calc_avg_ms0_t(ms0_vec=ms0[1:n.juv], ms0_avg_index_vec=juv.f.indices[1:n.juv.marked.yr[t],t])
  
  #Derived parameter: sd of estimated and real mismatches to have an idea of the variability within years
  sd_mean_ms_all[t]<-calc_sd_ms0_t(ms0_vec=ms0[1:n.juv], ms0_avg_index_vec=juv.f.indices[1:n.juv.marked.yr[t],t])
  
  }
  
  
  #Using this mean mismatch value, predict average annual juvenile survival from linear predictor 
  #First period with no beta hunt
  for (t in 2:end.occasion.p1){
    
    #Compute the mismatch value to be put inside the linear predictor
    mean_ms_all_scaled[t]<-(mean_ms_all[t]+min.ms-1-scale.ms.mean)/scale.ms.sd
    
    logit(Sj.t[t])<-  phi.J + beta.ms * mean_ms_all_scaled[t] + beta.peakN * scaled.peakN[t] + eps.phiJ.t[t]
    
  }
  
  
  #2nd and 3rd periods with their respective beta hunt
  for (t in (end.occasion.p1+1):(n.occasions-1)){
    
    mean_ms_all_scaled[t]<-(mean_ms_all[t]+min.ms-1-scale.ms.mean)/scale.ms.sd
    
    logit(Sj.t[t])<-  phi.J + beta.ms * mean_ms_all_scaled[t] +  beta.hunt.juv[hunt[t]] + beta.peakN * scaled.peakN[t] + eps.phiJ.t[t]
  }#end for (t in (end.occasion.p1+1):(n.occasions-1))
  
  
  
  
  #mismatch effect on S - continuous predictions
  for(i in 1:ms.pred){
    
    logit(S.pred.ms[i])<- phi.J + beta.ms * range.mismatch[i]
    
  }#end for(i in 1:ms.pred)
  
  #mismatch effect on S - predictions including peakN effect, with range of mismatch observed for each pheno bin
  for(i in 1:ms.pred.pheno){
    
    logit(S.pred.ms.early[i])<- phi.J + beta.ms * range.mismatch.pheno.early[i] + beta.peakN * scaled.pN.early
    logit(S.pred.ms.med[i])<- phi.J + beta.ms * range.mismatch.pheno.med[i] + beta.peakN * scaled.pN.med
    logit(S.pred.ms.late[i])<- phi.J + beta.ms * range.mismatch.pheno.late[i] + beta.peakN * scaled.pN.late
    
  }#end for(i in 1:ms.pred.pheno)
  
  
  #mismatch effect on S - prediction for each bin (to make sure our effect is indeed linear)
  for(c in 1:n.ms.class){
    
    S.pred.ms.bin[c]<-phi.J + beta.ms * mismatch.scaled[c]
    
  }# end  for(c in 1:n.ms.class)
  
})


# Nimble functions to be used within the nimbleModel to compute annual mean mismatch and its sd ====

# Nimble function to calculate average annual mismatch from individual mismatch predictions
calc_avg_ms0_t <- nimbleFunction(
  run = function(ms0_vec = double(1), ms0_avg_index_vec = double(1)) { # all model variables should be doubles, even if they hold integer values
    ans <- 0
    n <- length(ms0_avg_index_vec)
    if(n==0) return(ans)
    for(i in 1:n) {
      ans <- ans + (ms0_vec[ms0_avg_index_vec[i]])
    }
    ans <- ans/n
    return(ans)
    returnType(double())
  })

# Nimble function to calculate sd of mean mismatch (simply using sd() won't work inside a nimble model)
calc_sd_ms0_t <- nimbleFunction(
  run = function(ms0_vec = double(1), ms0_avg_index_vec = double(1)) { # all model variables should be doubles, even if they hold integer values
    mn <- 0
    ans.sd <- 0
    n <- length(ms0_avg_index_vec)
    if(n==0) return(ans.sd)
    for(i in 1:n) {
      mn <- mn + (ms0_vec[ms0_avg_index_vec[i]])
    }
    
    mn<-mn/n
    
    SSE <- 0
    for(i in 1:n) {
      SSE <- SSE + ((ms0_vec[ms0_avg_index_vec[i]]) - mn)^2 
    }
    ans.sd <- (SSE/(n-1))^(1/2)
    return(ans.sd)
    returnType(double())
  })




#Set initial values for all parameters to be estimated
#This is also needed for predictions, for instance the estimated age of all juveniles of unknown age

#Initial values
the.inits.joint <- function(){list(
  #### AGE MODEL ##### #
  int_age = runif(1,20,40),
  beta_prim9 = runif(1,-5,5),
  sd.prim = runif(1,0.01,5),
  sd.year.prim = runif(1,0.01,5),
  age.at.B.est = rep(30, times=length(b.age.unk.vec)),
  
  ##### SURVIVAL MODEL ##### #
  phi.A= runif(1, -3, 3),
  phi.J= runif(1, -3, 3),
  beta.p.L = runif(1, 0, 1),
  beta.p.f = runif(1,-2, 2),
  beta.ms = runif(1,-2,2),
  beta.peakN = runif(1,-2,2),
  beta.hunt.ad = runif(my.constants.joint$n.phunt,-2,2),
  beta.hunt.juv = runif(my.constants.joint$n.phunt,-2,2),
  int.p = runif(1,-5,5),
  int.r.ad = runif(1, -5, 5),
  int.r.juv = runif(1, -5, 5),
  sigma.phiA = runif(1,0,3),
  sigma.phiJ = runif(1,0,3),
  sigma.p = runif(1,0,3),
  sigma.r.ad = runif(1,0,3),
  sigma.r.juv = runif(1,0,3),
  paH = runif(2,0,1),
  paE = runif(2,0,1),
  lpjH = runif(2,-5,5),
  lpjE = runif(2,-5,5))}

#Pack data and constants
#Data
#Normally, all the objects in my.data.joint are defined in the data transformation section
my.data.joint <- list(age.at.B = known_ages,
                      prim9 = as.vector(scale(prim9_lghts)),
                      mismatch.known=mismatch.known,
                      peakN=pheno$peakN,
                      scaled.peakN=pheno$peakN_scaled,
                      scaled.pN.early=scaled.pN.early,
                      scaled.pN.med=scaled.pN.med,
                      scaled.pN.late=scaled.pN.late,
                      julian_date_B_unk = goose.data$julian.date.B[b.age.unk.vec],
                      ms.class.vec = ms.class.vec,     #Index to reclassify mismatch values into 11 categories
                      y=rCH)


#Constants
my.constants.joint <- list(
  
  #### Constants for age part of model ##### #
  
  n.wbtg=length(b.age.kwn.vec),     # Number of birds with webtags (known age birds)
  n.not.wbtg=length(b.age.unk.vec), # Number of birds without webtags (unknown age birds)
  b.age.kwn.vec=b.age.kwn.vec,      # Vector containing the index (position in the dataset) of the birds of known age
  b.age.unk.vec=b.age.unk.vec,      # Vector containing the index (position in the dataset) of the birds of unknown age
  n.yrs = (length(pheno$year)-1),   # Number of years to loop over random year intercept (minus 1 since we set the intercept for 1990 manually)
  yr.unk = f[b.age.unk.vec],        # Year of marking for each bird of unknown age
  yr.kwn = f[b.age.kwn.vec],        # Year of marking for each bird of known age
  
  
  
  #### Constants for survival part of model ##### #
  
  #Numbers to feed to for loops of different lengths (to avoid making these calculations within model code)
  n.phunt=2,                                     # Number of periods with different hunting regulations (excluding period #1)
  end.occasion.p1=max(period1),                  # Occasion preceding the implantation of measures in Canada in 1999
  end.occasion.p2=max(period2),                  # Occasion preceding the implantation of measures in USA in 2009
  n.juv=length(juv),                             # Total number of juveniles
  n.ms.class = length(unique(ms.class.vec)),     # Number of classes for mismatch effect estimation
  n.sex=2,                                       # Number of sex classes considered
  ms.pred=length(range.mismatch.yr),             # Number of mismatch values over which to predict survival
  ms.pred.pheno=length(range.mismatch.pheno.med),# Number of mismatch values over which to predict survival for different phenology timing
  
  #Time indices
  f = f,                                  # Occasion of initial marking (first capture) for all individuals
  n.occasions = dim(rCH)[2],              # Number of capture occasions
  hunt=c(rep(0, times=length(period1)),   # Index of beta.hunt in effect at each occasion (only defined for periods 2 and 3)
         rep(1, times=length(period2)),   
         rep(2, times=length(period3))),  

  #ID indices
  nind = dim(rCH)[1],                     # Total number of individuals
  gi.ad=gi.ad,                            # Index for transition matrix (all adults share the matrix slice indexed at n.juv+1)
  juv.f.indices=juv.f.indices,            # Indices (position) of each juvenile marked in each year to compute average annual mismatch and use this to predict mean annual survival for the entire dataset          
  n.juv.marked.yr=n.juv.marked.yr,        # Total number of juveniles marked in each year (needed to compute mean annual mismatch)
  
  #Other constants:
  min.ms = min(pot.ms.vals),                              # Feed smallest mismatch to model to be sure to have enough classes
  mismatch.scaled = average.bin.ms.scaled,                # The value taken by the mismatch covariate for each bin in order to use mismatch as a continuous covariate
  scale.ms.mean=scale.ms.mean,                            # Mean of mismatch value from birds of known age to be used to scale mean annual mismatch used for predictions
  scale.ms.sd=scale.ms.sd,                                # SD of mismatch value from birds of known age to be used to scale mean annual mismatch used for predictions
  age=age,                                                # Age class (juv = 1, ad = 2) for each bird
  sex=sex,                                                # Sex class (m = 1, f = 2) for each bird
  range.mismatch=range.mismatch.yr,                       # range of mismatch observed for each year (for survival predictions)
  range.mismatch.pheno.early=range.mismatch.pheno.early,  # range of mismatch observed when phenology is early
  range.mismatch.pheno.med=range.mismatch.pheno.med,      # range of mismatch observed when phenology is average
  range.mismatch.pheno.late=range.mismatch.pheno.late)    # range of mismatch observed when phenology is late

#Parameters to track
my.parameters.joint<- c(
  
  ##### Parameters for the age model #### #
  #'age.at.B.est','mismatch.all', #removed because takes too much memory to track, but possible if needed. Could also be tracked in parameters2 with a higher thinning rate
  'int_age','beta_prim9','sd.prim','sd.year.prim',
  
  ##### Parameters for the survival model #### #
  #Survival parameters
  "phi.A", 'sigma.phiA', 'eps.phiA.t',
  "phi.J", 'sigma.phiJ', 'eps.phiJ.t',
  "beta.ms","beta.peakN",'beta.hunt.ad','beta.hunt.juv',
  
  #Recovery parameters
  "int.r.ad", 'sigma.r.ad', 'eps.r.t.ad',
  "int.r.juv", 'sigma.r.juv', 'eps.r.t.juv',
  
  #Recapture parameters
  'int.p', 'sigma.p', 'eps.p.t',
  "beta.p.L","beta.p.f",
  
  #Heterogeneity parameters
  'lpjH', 'lpjE', 
  
  
  #Model predictions
  'Sj.t','Sa',                                       # Annual survival probabilities
  'Sa.mean.p1', 'Sa.mean.p2', 'Sa.mean.p3',          # Adult mean annual survival probability by period
  'Sj.mean.p1', 'Sj.mean.p2', 'Sj.mean.p3',          # Juvenile mean annual survival probability by period
  'S.pred.ms','S.pred.ms.bin',                       # Juvenile survival for continuous and categorical mismatch covariates
  'S.pred.ms.early','S.pred.ms.med','S.pred.ms.late',# Juvenile survival for continuous mismatch under 3 different phenology timing
  
  'r.ad', 'r.juv',                                   # Annual recovery probabilities
  
  'p.high.f','p.low.f',                              # Annual recapture probabilities for females
  'p.high.m','p.low.m',                              # Annual recapture probabilities for males
  
  'paH','paE',                                       # Heterogeneity grouping and emigration probabilities for adults
  'pjH', 'pjE', 'pjL',                               # Heterogeneity grouping and emigration probabilities for juveniles
           
  'mean_ms_all','sd_mean_ms_all')                    # Mean and sd of annual mismatch 
           
#Other parameters to track with a higher thinning rate (logProbs can be used for CV & other model performance statistics)
my.parameters.joint.thin2<- c('logProb_age.at.B','logProb_y')



# Rename objects to fit in the model definition script below
myConstants = my.constants.joint
myData = my.data.joint
myParameters = my.parameters.joint
myParameters2 = my.parameters.joint.thin2
myCode = joint_mismatch_surv_analysis_optz





debut=Sys.time()

#Build model
gsg.mod <- nimbleModel(code = myCode,
                       data = myData,
                       constants = myConstants,
                       inits = the.inits.joint(),
                       calculate=F)

paste('built model',Sys.time())
(time_built=Sys.time()-debut)

# Configure MCMC
debut=Sys.time()
conf <- configureMCMC(gsg.mod,monitors=myParameters, monitors2=myParameters2, 
                      useConjugacy = F, enableWAIC = T)
Sys.time()
gsg.MCMC <- buildMCMC(conf)
paste('built MCMC',Sys.time())

#Compile model and MCMC 
C.gsg.mod<-compileNimble(gsg.mod)
Cgsg.MCMC <- compileNimble(gsg.MCMC, project=gsg.mod)
paste('compiled MCMC and model',Sys.time())
fin=Sys.time()
(time_mcmc=fin-debut)


#Before running the model define functions to get and set model and MCMC state and variables to restart chains in a different R session if needed
getStateVariableNames <- function(samplerDef) {
  resetMethod <- body(samplerDef$reset)
  stateVars <- character()
  if(resetMethod[[1]] != '{') stop('something wrong')
  numLines <- length(resetMethod)
  for(i in 1:numLines) {
    if(i == 1) next
    thisLine <- resetMethod[[i]]
    if(thisLine[[1]] == '<<-') {
      LHS <- thisLine[[2]]
      if(!is.name(LHS)) stop('haven\'t dealt with non-name-LHS case yet')
      stateVars <- c(stateVars, as.character(LHS))
    }
    if('my_calcAdaptationFactor' %in% all.names(thisLine)) {
      stateVars <- c(stateVars, 'my_calcAdaptationFactor')
    }
  }
  setupMethod <- body(samplerDef$setup)
  if('empirSamp' %in% all.names(setupMethod)) stateVars <- c(stateVars, 'empirSamp')
  return(stateVars)
}

getModelState <- function(model) {
  modelVarNames <- model$getVarNames()
  modelVarValuesList <- vector('list', length(modelVarNames))
  names(modelVarValuesList) <- modelVarNames
  for(var in modelVarNames) {
    modelVarValuesList[[var]] <- model[[var]]
  }
  return(modelVarValuesList)
}

getMCMCstate <- function(conf, mcmc) {
  stateVarNamesList <- vector('list', length(conf$samplerConfs))
  mcmcStateValuesList <- vector('list', length(conf$samplerConfs))
  for(i in seq_along(conf$samplerConfs)) {
    samplerDef <- conf$getSamplerDefinition(i)
    theseStateNames <- getStateVariableNames(samplerDef)
    theseStateValuesList <- vector('list', length(theseStateNames))
    names(theseStateValuesList) <- theseStateNames
    for(j in seq_along(theseStateNames)) {
      if(is.nf(mcmc)) {
        if(theseStateNames[j] == 'my_calcAdaptationFactor') {
          theseStateValuesList[[j]] <- list(timesAdapted = mcmc$samplerFunctions$contentsList[[i]][[theseStateNames[j]]]$timesAdapted,
                                            gamma1 = mcmc$samplerFunctions$contentsList[[i]][[theseStateNames[j]]]$gamma1)
        } else
          theseStateValuesList[[j]] <- mcmc$samplerFunctions$contentsList[[i]][[theseStateNames[j]]]
      }
      if(is.Cnf(mcmc)) {
        if(theseStateNames[j] == 'my_calcAdaptationFactor') {
          theseStateValuesList[[j]] <- list(timesAdapted = valueInCompiledNimbleFunction(mcmc$Robject$samplerFunctions$contentsList[[i]]$my_calcAdaptationFactor$.CobjectInterface, 'timesAdapted'),
                                            gamma1 = valueInCompiledNimbleFunction(mcmc$Robject$samplerFunctions$contentsList[[i]]$my_calcAdaptationFactor$.CobjectInterface, 'gamma1'))
        } else
          theseStateValuesList[[j]] <- valueInCompiledNimbleFunction(mcmc$samplerFunctions[[i]], theseStateNames[j])
      }
    }
    mcmcStateValuesList[[i]] <- theseStateValuesList
  }
  return(mcmcStateValuesList)
}



#Nimble MCMC parameters
n.runs<-9
n.thin<-3
n.thin2<-30
n.iter <- 1111



# Below we use some script to run the model for ~1000 iterations at a time, save the results, model data and MCMC state
# and continue running the model. Because the model can take several weeks to generate a decent posterior sample, this 
# allows saving the progress at regular intervals in case of a crash. Also, if you want to pick up the MCMC where it
# ended (n. eff too small, convergence not quite attained, etc etc), the 3 functions above allow to save the information 
# needed to later set the model state to the state it was at the last save point. The functions to set the 
# MCMC state are provided at the end of the script. These functions and the few lines of code below it should be 
# incorporated into the script before running the model (but after building and compiling the model!), 
# so just below here. Careful to not get mixed up between chains!

start.chain=Sys.time()
#First test run, make sure everything works with a reduced dataset (lines commented at the very top of the script), 
#that there's no warnings, everything saves properly etc. before proceeding to the real analysis
#we always remove the burnin iterations after the fact when looking at results
Cgsg.MCMC$run(niter=30, nburnin=0, thin=n.thin, thin2=n.thin2,  progressBar=T)
end.chain=Sys.time()
(time.chain<-end.chain-start.chain)

#Extract and save samples
chain1<-as.matrix(Cgsg.MCMC$mvSamples)
saveRDS(chain1,file = './result_chain1/chain1_run0.rds')

cat(paste0('saved_samples init, run 0 at ',Sys.time(),'\n', sep=''))


chain1_logProbs<-as.matrix(Cgsg.MCMC$mvSamples2)
cat(paste0('matrix logprobs init, run 0 at ',Sys.time(),'\n', sep=''))

saveRDS(chain1_logProbs,file = './result_chain1/chain1_run0_logProbs.rds')
cat(paste0('saved logprobs init, run 0 at ',Sys.time(),'\n', sep=''))


#Extract model and MCMC state and save them
stateList <- list(modelState = getModelState(C.gsg.mod),
                  mcmcState = getMCMCstate(conf=conf, mcmc=Cgsg.MCMC),
                  rs = .Random.seed)

saveRDS(stateList, file = './result_chain1/model_state.rds')

#Extract WAIC up to here
WAIC<-Cgsg.MCMC$getWAIC()

rm(stateList,WAIC)

for(i in 1:n.runs){
start.chain=Sys.time()
#################################################################################################################  
#Run 1.1
Cgsg.MCMC$run(niter=n.iter, nburnin=0, thin=n.thin, thin2=n.thin2, progressBar=T, reset=F, resetMV=T)
end.chain=Sys.time()
(time.chain<-end.chain-start.chain)

cat(paste0('ran chain 1/5, run ',i,' at ',Sys.time(),'\n', sep=''))

#Extract and save samples
chain1<-as.matrix(Cgsg.MCMC$mvSamples)
saveRDS(chain1,file = paste0('./result_chain1/chain1_run',i,'.rds', sep=''))
cat(paste0('saved_samples 1/5, run ',i,' at ',Sys.time(),'\n', sep=''))

chain1_logProbs<-as.matrix(Cgsg.MCMC$mvSamples2)
cat(paste0('matrix logProbs 1/5, run ',i,' at ',Sys.time(),'\n', sep=''))

saveRDS(chain1_logProbs,file = paste0('./result_chain1/chain1_run',i,'_logProbs.rds', sep=''))
cat(paste0('saved logProbs 1/5, run ',i,' at ',Sys.time(),'\n', sep=''))


#Extract model and MCMC state and save them
stateList <- list(modelState = getModelState(C.gsg.mod),
                  mcmcState = getMCMCstate(conf=conf, mcmc=Cgsg.MCMC),
                  rs = .Random.seed)

saveRDS(stateList, file = './result_chain1/model_state.rds')
cat(paste0('saved statelist 1/5, run ',i,' at ',Sys.time(),'\n', sep=''))

#Extract WAIC up to here
WAIC<-Cgsg.MCMC$getWAIC()

saveRDS(WAIC, file=paste0('./result_chain1/waic_run',i,'.rds', sep=''))
cat(paste0('saved WAIC 1/5, run ',i,' at ',Sys.time(),'\n', sep=''))

rm(stateList,WAIC)

#################################################################################################################  
#Run 1.2
Cgsg.MCMC$run(niter=n.iter, nburnin=0, thin=n.thin, thin2=n.thin2, progressBar=T, reset=F, resetMV=T)

cat(paste0('ran chain 2/5, run ',i,' at ',Sys.time(),'\n', sep=''))


#Extract and save samples
chain1<-rbind(chain1,as.matrix(Cgsg.MCMC$mvSamples))
saveRDS(chain1,file = paste0('./result_chain1/chain1_run',i,'.rds', sep=''))
cat(paste0('saved_samples 2/5, run ',i,' at ',Sys.time(),'\n', sep=''))

chain1_logProbs<-rbind(chain1_logProbs,as.matrix(Cgsg.MCMC$mvSamples2))
cat(paste0('matrix logProbs 2/5, run ',i,' at ',Sys.time(),'\n', sep=''))

saveRDS(chain1_logProbs,file = paste0('./result_chain1/chain1_run',i,'_logProbs.rds', sep=''))
cat(paste0('saved logProbs 2/5, run ',i,' at ',Sys.time(),'\n', sep=''))


#Extract model and MCMC state and save them
stateList <- list(modelState = getModelState(C.gsg.mod),
                  mcmcState = getMCMCstate(conf=conf, mcmc=Cgsg.MCMC),
                  rs = .Random.seed)

saveRDS(stateList, file = './result_chain1/model_state.rds')
cat(paste0('saved statelist 2/5, run ',i,' at ',Sys.time(),'\n', sep=''))

#Extract WAIC up to here
WAIC<-Cgsg.MCMC$getWAIC()

saveRDS(WAIC, file=paste0('./result_chain1/waic_run',i,'.rds', sep=''))
cat(paste0('saved WAIC 2/5, run ',i,' at ',Sys.time(),'\n', sep=''))

rm(stateList, WAIC)

#################################################################################################################  
#Run 1.3
Cgsg.MCMC$run(niter=n.iter, nburnin=0, thin=n.thin, thin2=n.thin2, progressBar=T, reset=F, resetMV=T)
cat(paste0('ran chain 3/5, run ',i,' at ',Sys.time(),'\n', sep=''))

#Extract and save samples
chain1<-rbind(chain1,as.matrix(Cgsg.MCMC$mvSamples))
saveRDS(chain1,file = paste0('./result_chain1/chain1_run',i,'.rds', sep=''))
cat(paste0('saved_samples 3/5, run ',i,' at ',Sys.time(),'\n', sep=''))

chain1_logProbs<-rbind(chain1_logProbs,as.matrix(Cgsg.MCMC$mvSamples2))
cat(paste0('matrix logProbs 3/5, run ',i,' at ',Sys.time(),'\n', sep=''))

saveRDS(chain1_logProbs,file = paste0('./result_chain1/chain1_run',i,'_logProbs.rds', sep=''))
cat(paste0('saved logProbs 3/5, run ',i,' at ',Sys.time(),'\n', sep=''))


#Extract model and MCMC state and save them
stateList <- list(modelState = getModelState(C.gsg.mod),
                  mcmcState = getMCMCstate(conf=conf, mcmc=Cgsg.MCMC),
                  rs = .Random.seed)

saveRDS(stateList, file = './result_chain1/model_state.rds')
cat(paste0('saved statelist 3/5, run ',i,' at ',Sys.time(),'\n', sep=''))

#Extract WAIC up to here
WAIC<-Cgsg.MCMC$getWAIC()

saveRDS(WAIC, file=paste0('./result_chain1/waic_run',i,'.rds', sep=''))
cat(paste0('saved WAIC 3/5, run ',i,' at ',Sys.time(),'\n', sep=''))

rm(stateList, WAIC)

#################################################################################################################  
#Run 1.4
Cgsg.MCMC$run(niter=n.iter, nburnin=0, thin=n.thin, thin2=n.thin2, progressBar=T, reset=F, resetMV=T)
cat(paste0('ran chain 4/5, run ',i,' at ',Sys.time(),'\n', sep=''))

#Extract and save samples
chain1<-rbind(chain1,as.matrix(Cgsg.MCMC$mvSamples))
saveRDS(chain1,file = paste0('./result_chain1/chain1_run',i,'.rds', sep=''))
cat(paste0('saved_samples 4/5, run ',i,' at ',Sys.time(),'\n', sep=''))

chain1_logProbs<-rbind(chain1_logProbs,as.matrix(Cgsg.MCMC$mvSamples2))
cat(paste0('matrix logProbs 4/5, run ',i,' at ',Sys.time(),'\n', sep=''))

saveRDS(chain1_logProbs,file = paste0('./result_chain1/chain1_run',i,'_logProbs.rds', sep=''))
cat(paste0('saved logProbs 4/5, run ',i,' at ',Sys.time(),'\n', sep=''))


#Extract model and MCMC state and save them
stateList <- list(modelState = getModelState(C.gsg.mod),
                  mcmcState = getMCMCstate(conf=conf, mcmc=Cgsg.MCMC),
                  rs = .Random.seed)

saveRDS(stateList, file = './result_chain1/model_state.rds')
cat(paste0('saved statelist 4/5, run ',i,' at ',Sys.time(),'\n', sep=''))

#Extract WAIC up to here
WAIC<-Cgsg.MCMC$getWAIC()

saveRDS(WAIC, file=paste0('./result_chain1/waic_run',i,'.rds', sep=''))
cat(paste0('saved WAIC 4/5, run ',i,' at ',Sys.time(),'\n', sep=''))

rm(stateList, WAIC)

#################################################################################################################  
#Run 1.5
Cgsg.MCMC$run(niter=n.iter, nburnin=0, thin=n.thin, thin2=n.thin2, progressBar=T, reset=F, resetMV=T)
cat(paste0('ran chain 5/5, run ',i,' at ',Sys.time(),'\n', sep=''))

#Extract and save samples
chain1<-rbind(chain1,as.matrix(Cgsg.MCMC$mvSamples))
saveRDS(chain1,file = paste0('./result_chain1/chain1_run',i,'.rds', sep=''))
cat(paste0('saved_samples 5/5, run ',i,' at ',Sys.time(),'\n', sep=''))

chain1_logProbs<-rbind(chain1_logProbs,as.matrix(Cgsg.MCMC$mvSamples2))
cat(paste0('matrix logProbs 5/5, run ',i,' at ',Sys.time(),'\n', sep=''))

saveRDS(chain1_logProbs,file = paste0('./result_chain1/chain1_run',i,'_logProbs.rds', sep=''))
cat(paste0('saved logProbs 5/5, run ',i,' at ',Sys.time(),'\n', sep=''))


#Extract model and MCMC state and save them
stateList <- list(modelState = getModelState(C.gsg.mod),
                  mcmcState = getMCMCstate(conf=conf, mcmc=Cgsg.MCMC),
                  rs = .Random.seed)

saveRDS(stateList, file = './result_chain1/model_state.rds')
cat(paste0('saved statelist 5/5, run ',i,' at ',Sys.time(),'\n', sep=''))

#Extract WAIC up to here
WAIC<-Cgsg.MCMC$getWAIC()

saveRDS(WAIC, file=paste0('./result_chain1/waic_run',i,'.rds', sep=''))
cat(paste0('saved WAIC 5/5, run ',i,' at ',Sys.time(),'\n', sep=''))

rm(stateList, chain1, chain1_logProbs, WAIC)
end.chain_r1=Sys.time()



cat(paste0('finished run ',i,' at ',Sys.time(),' in ',(end.chain_r1-start.chain), '\n', sep=''))

}

# #Functions to set model and MCMC states and restart MCMC from the endpoint of a previous run
# setModelState <- function(model, modelState) {
#   modelVarNames <- model$getVarNames()
#   if(!identical(sort(modelVarNames), sort(names(modelState)))) stop('saved model variables don\'t agree')
#   for(var in modelVarNames) {
#     model[[var]] <- modelState[[var]]
#   }
#   #invisible(model$calculate())
# }
# 
# setMCMCstate <- function(conf, mcmc, mcmcState) {
#   if(length(mcmcState) != length(conf$samplerConfs)) stop('saved mcmc samplers don\'t agree')
#   for(i in seq_along(conf$samplerConfs)) {
#     theseStateValuesList <- mcmcState[[i]]
#     for(j in seq_along(theseStateValuesList)) {
#       samplerStateName <- names(theseStateValuesList)[j]
#       if(is.nf(mcmc)) {
#         if(samplerStateName == 'my_calcAdaptationFactor') {
#           mcmc$samplerFunctions$contentsList[[i]]$my_calcAdaptationFactor$timesAdapted <- theseStateValuesList[[j]]$timesAdapted
#           mcmc$samplerFunctions$contentsList[[i]]$my_calcAdaptationFactor$gamma1 <- theseStateValuesList[[j]]$gamma1
#         } else {
#           mcmc$samplerFunctions$contentsList[[i]][[samplerStateName]] <- theseStateValuesList[[samplerStateName]]
#         }
#       }
#       if(is.Cnf(mcmc)) {
#         if(samplerStateName == 'my_calcAdaptationFactor') {
#           invisible(valueInCompiledNimbleFunction(mcmc$Robject$samplerFunctions$contentsList[[i]]$my_calcAdaptationFactor$.CobjectInterface, 'timesAdapted', theseStateValuesList[[j]]$timesAdapted))
#           invisible(valueInCompiledNimbleFunction(mcmc$Robject$samplerFunctions$contentsList[[i]]$my_calcAdaptationFactor$.CobjectInterface, 'gamma1', theseStateValuesList[[j]]$gamma1))
#         } else {
#           invisible(valueInCompiledNimbleFunction(mcmc$samplerFunctions[[i]], samplerStateName, theseStateValuesList[[samplerStateName]]))
#         }
#       }
#     }
#   }
# }
# 
# #Load info on last saved model state
# stateList <- readRDS(file = "./model_state_chain1.rds")
# 
# modelState <- stateList$modelState
# mcmcState <- stateList$mcmcState
# seed <- stateList$rs
# 
# ## restore the saved "state" into the new model and new MCMC
# setModelState(C.gsg.mod, modelState)
# setMCMCstate(conf, Cgsg.MCMC, mcmcState)
# 
# .Random.seed<-seed
# 
# 
# rm(stateList, modelState, mcmcState, seed)