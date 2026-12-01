

######### mismatch effect on size and weight ################

#Setup ====

#Load packages
library(lme4)
library(ggplot2)
library(tidyverse)
library(showtext)
font_families()
font_add(family='Selawik',regular = 'C:\\Users\\Frederic\\AppData\\Local\\Microsoft\\Windows\\Fonts\\selawik.semilight.ttf',bold='C:\\Users\\Frederic\\AppData\\Local\\Microsoft\\Windows\\Fonts\\selawik.semibold.ttf')
showtext_auto()

#Some useful functions
#Function for 'not in'
'%!in%' <- function(x,y)!('%in%'(x,y))

#Function for calculating difference in number of lines between 2 dataframes
diff<-function(x,y){nrow(x)-nrow(y)}

setwd('~/recherche/these_FL/chap5')

#Load data
load('juvmismatch/data/NIPOS_to_exclude.RData')


peakN_dat<-readRDS(file='juvmismatch/data/peakN_avhrr_FL.RDS')%>%
  mutate(an_B=year)


info.wbtg <- read_csv2("juvmismatch/data/infoWEBTAGS.txt", col_names=T,  col_types = 'nccnccccccccnnnndddddnncccc')%>%
  dplyr::rename(webtag_IDFK=webtag_ID)

band.raw<-read_csv2("juvmismatch/data/allBAND.txt", col_names=T,  col_types = 'ddccccccccnnnncddcnnddddddccnnnnnncc')%>%
  filter(NIPO_B %!in% exclude$NIPO_B)

measures_day1 <- read_csv2("juvmismatch/data/infoWEBTAGS.txt", col_names=T,  col_types = 'nccnccccccccnnnndddddnncccc')%>%
  dplyr::rename(webtag_IDFK=webtag_ID)%>%
  filter(!is.na(culmen_W),
         !is.na(tete_W),
         !is.na(poids_W),
         !is.na(tarseO_W))%>%
  mutate(age=1)%>%
  dplyr::select(webtag_IDFK,an_W,doy_W=jour_julien_W,age,poids_W,tete_W,culmen_W,tarseO_W)

# Validate use of weight at banding divided by age as a valid approximate growth rate ====

#First make sure we can use weight at banding/age as a growth rate
#Using birds measured both at birth and at banding, we compute the true growth rate and the approximated growth rate

#Merge banding and webtag datasets and filter so that we only have those measured at both occasions
web_recaps<-band.raw%>%
  mutate(date_B=paste(an_B,mo_B,dat_B,sep='-'))%>%
  mutate(doy_B=yday(date(as.POSIXct(strptime(date_B, "%Y-%m-%d")))))%>%
  inner_join(measures_day1,by='webtag_IDFK')%>%
  left_join(peakN_dat, by='an_B')%>%
  filter(!is.na(poids_B),
         an_B==an_W)%>%
  mutate(age_at_B=doy_B-doy_W,
         age_W=1,
         mismatch=doy_W-peakN,
         g.rate=(poids_B-poids_W)/age_at_B, #true growth rate, with difference between weight at banding and weight at day 1 divided by age at banding
         g.rate2=poids_B/age_at_B)%>%       #approx growth rate, with weight at banding divided by age at banding (like assuming birds weigh 0 grams at birth)
  dplyr::select(NIPO_B, date_B, an_B, doy_B, tete_B, culmen_B, tarseO_B, poids_B, survie_B, an_W, doy_W, age_at_B, age_W, poids_W, tete_W, culmen_W, tarseO_W, peakN, mismatch,g.rate,g.rate2)


web_recaps_long<-web_recaps%>%
  pivot_longer(
    cols = matches("^(poids|tete|culmen|tarseO|doy|age)_[BW]$"),
    names_to = c(".value", "event"),
    names_pattern = "(.*)_([BW])$",
    names_transform = list(time = as.integer)
    )
  

#See if rates are meaningfully different
compare_rates<-data.frame(rate=c(web_recaps$g.rate,web_recaps$g.rate2), method=rep(c('rate','age'), each=nrow(web_recaps)))

plot(lm(data=compare_rates, rate~method))
summary(lm(data=compare_rates, rate~method)) #growth rates are on average 2.6g/day higher when using the approximation

#Lets see if this impacts the estimated effect of the mismatch
mod_grate<-lm(data=web_recaps, g.rate~mismatch) #effect of mismatch with true rate
plot(mod_grate) #all OK

mod_grate2<-lm(data=web_recaps, g.rate2~mismatch) #effect of mismatch with approx rate
plot(mod_grate2) #all OK

summary(mod_grate)
summary(mod_grate2)

#Compare coefficients and their 95%CI
rbind('true rate'=confint(mod_grate)[2,],'approx rate'=confint(mod_grate2)[2,])
rbind('true rate'=coef(mod_grate)[2],'approx rate'=coef(mod_grate2)[2])
#Very similar, OK to use the approx rate to make sure we have as much data as possible (all recaptured webtagged juvs) at our disposition



#Look at the entire dataset

webtags_all <- band.raw%>%
  filter(!is.na(webtag_IDFK))%>%
  inner_join(info.wbtg,by='webtag_IDFK')%>%
  filter(!is.na(poids_B),
         !is.na(tete_B),
         !is.na(culmen_B),
         !is.na(prim9_B),
         !is.na(tarseO_B))%>%
  dplyr::select(NIPO_B,injection_B,webtag_IDFK,dat_B,mo_B,an_B,sexe_B,aile_B,prim9_B,tete_B,culmen_B,tarseO_B,poids_B,an_W,doy_W=jour_julien_W,date_W,mois_W, culmen_W,tete_W,tarseO_W,poids_W,survie_W,age_B)%>%
  mutate(date_B=paste(an_B,mo_B,dat_B,sep='-'))%>%
  mutate(doy_B=yday(date(as.POSIXct(strptime(date_B, "%Y-%m-%d")))))%>%
  filter(doy_B<240,          #remove those caught in fall
         age_B==4,           #Remove webtags caught once birds were adults
         an_B==an_W) %>%     #Make sure they were banded on the same year they were born
  mutate(age_at_B= doy_B-doy_W)%>%  #Compute true age in days at banding
  inner_join(peakN_dat, by='an_B')%>% #add date of peak plant quality
  mutate(mismatch.all=(doy_B-age_at_B)-peakN, #compute mismatch for each bird
         mismatch.cat=ifelse(mismatch.all<12,'low','high'), #Categorize mismatch
         approx_grate=poids_B/age_at_B,
         pheno=ifelse(peakN<=179, 'early','late'))%>% #compute approximative growth rate (weight at banding/age at banding)
  dplyr::select(ID=NIPO_B,an_B,doy_B,age_at_B,poids_B,tete_B,culmen_B,tarseO_B, mismatch.cat, mismatch=mismatch.all,approx_grate, peakN, pheno)



#Graphs to look at how weight varies with date of capture and the role of mismatch and phenology
ggplot(data=webtags_all, aes(x=doy_B, y=poids_B, col=mismatch.cat))+
  geom_point()+
  geom_smooth(method=lm)+
  facet_wrap(~pheno)

#Same but put on a single plot
ggplot(data=webtags_all, aes(x=doy_B, y=poids_B, col=mismatch.cat, lty=pheno, shape=pheno))+
  geom_point()+
  geom_smooth(method=lm)


#Graphs to look at how weight varies with age and the role of mismatch and phenology
ggplot(data=webtags_all, aes(x=age_at_B, y=poids_B, col=mismatch.cat))+
  geom_point()+
  geom_smooth(method=lm)+
  facet_wrap(~pheno)


#Look at how growth rate varies with mismatch
ggplot(data=webtags_all, aes(x=mismatch, y=approx_grate, col=mismatch.cat))+
  geom_point()+
  geom_smooth(method=lm)+
  facet_wrap(~pheno)


#Look at whether growth rate depends on gln age -- yes, so difficult to use that measure
ggplot(data=webtags_all, aes(x=age_at_B, y=approx_grate, col=mismatch.cat))+
  geom_point()+
  geom_smooth()+
  facet_wrap(~pheno)





mod_growth<-lm(data=webtags_all, approx_grate~mismatch)
plot(mod_growth) #all OK

summary(mod_growth)
confint(mod_growth)

ggplot(webtags_all, aes(x=mismatch,y=approx_grate, col=mismatch.cat))+
  geom_point()+
  geom_smooth()



mod_growth_bp<-lm(data=webtags_all, approx_grate~mismatch*mismatch.cat)
#plot(mod_growth_bp) #all OK
summary(mod_growth_bp)



mod_growth_cat<-lm(data=webtags_all, approx_grate~mismatch.cat)
plot(mod_growth_cat) #all OK
summary(mod_growth_cat)

library(AICcmodavg)

aictab(cand.set=list(mod_growth,mod_growth_cat,mod_growth_bp), modnames = c('~mismatch','~mismatch.cat','~mismatch*mismatch.cat'))


mod_growth_high<-lm(data=webtags_all%>%filter(mismatch.cat=='high'), approx_grate~mismatch)
mod_growth_low<-lm(data=webtags_all%>%filter(mismatch.cat=='low'), approx_grate~mismatch)

summary(mod_growth_high)
summary(mod_growth_low)

hist(webtags_all$mismatch)


-0.39*8

3*20

hist(webtags_all$approx_grate)

#################################################################


summary(lm(data=webtags_all, poids_B~age_at_B))

summary(lm(data=webtags_all%>%filter(mismatch.cat=='high'), poids_B~mismatch+age_at_B))
summary(lm(data=webtags_all%>%filter(mismatch.cat=='low'), poids_B~mismatch+age_at_B))

ggplot(data=webtags_all, aes(x=age_at_B, y=poids_B, col=mismatch.cat))+
  geom_point()+
  geom_smooth(method=lm)

mod_growth_bp_early<-lm(data=webtags_all%>%filter(pheno=='early'), approx_grate~mismatch*mismatch.cat)
mod_growth_bp_late<-lm(data=webtags_all%>%filter(pheno=='late'), approx_grate~mismatch*mismatch.cat)

summary(mod_growth_bp_early)
summary(mod_growth_bp_late)



  
ggplot(data=webtags_all, aes(x=age_at_B, y=poids_B, col=mismatch.cat, lty=pheno))+
  geom_point()+
  geom_smooth(method=lm)

mod_ageImis_pheno<-lm(data=webtags_all, poids_B~age_at_B*mismatch+peakN)
plot(mod_ageImis_pheno)

mod_ageImisIpheno<-lm(data=webtags_all, poids_B~age_at_B*mismatch+peakN+age_at_B:peakN)
plot(mod_ageImisIpheno)
  

aictab(cand.set=list(mod_ageImis_pheno,mod_ageImisIpheno), modnames=c('age*mis+pheno','age*mis*pheno'))

summary(mod_ageImisIpheno)



pred_data<-expand.grid(peakN=seq(from=range(webtags_all$peakN)[1], to=range(webtags_all$peakN)[2]),
                       mismatch=seq(from=0, to=25),
                       age_at_B=20:40)


pred_data$fit<-predict.lm(object  =mod_ageImisIpheno, newdata = pred_data)
pred_data$se<-predict.lm(object  =mod_ageImisIpheno, newdata = pred_data,se.fit = T)$se
pred_data$UCI<-pred_data$fit+1.95*pred_data$se
pred_data$LCI<-pred_data$fit-1.95*pred_data$se

ggplot(data=pred_data%>%filter(peakN==170),
       aes(y=fit, x=age_at_B, col=mismatch))+
  geom_point()
ggplot(data=pred_data%>%filter(peakN==190),
       aes(y=fit, x=age_at_B, col=mismatch))+
  geom_point()



summary(lm(data=webtags_all, mismatch~peakN))

cor.test(webtags_all$mismatch, webtags_all$age_at_B)


#Check how much older birds with bigger mismatch are compared to those with smaller mismatch
summary(lm(data=webtags_all, age_at_B~doy_B+mismatch.cat))

ggplot(data=webtags_all%>%mutate(pheno=ifelse(peakN<=179, 'early','late')), aes(y=age_at_B, x=doy_B, col=mismatch.cat))+
  geom_point()+
  geom_smooth(method=lm)+
  facet_wrap(~pheno)



webtags_all%>%filter(pheno=='late')%>%pull(mismatch.cat)%>%table()

#If we had numbers in column names instead of _letters...
# df_long <- df %>%
#   pivot_longer(
#     cols = matches("^(weight|size|height)[12]$"),
#     names_to = c(".value", "time"),
#     names_pattern = "(.*?)(\\d+)$",
#     names_transform = list(time = as.integer)
#   )



#Compute overall size index for goslings at birth (to compute growth rate)
#Principal components analysis of available skeletal measurements
pp_size<-princomp(web_recaps[,c('tarseO','culmen','tete')],cor=TRUE)
pp_size$loadings
summary(pp_size)

#Put PC1 scores into dataset
web_recaps$PC1<-pp_size$scores[,1]

ggplot(web_recaps, aes(y=PC1, x=age))+
  geom_point()+
  geom_smooth()




ggplot(web_recaps, aes(y=poids, x=doy))+
  geom_point()

ggplot(web_recaps%>%filter(an_B%in%c(1991,1992,1994,1996),NIPO_B!='963827'), aes(x = age, y = poids, group = NIPO_B, col=mismatch)) +
  geom_line() +
  geom_point(size = 3) +
  theme_classic() +
  labs(x = "Age", y = "Weight")


summary(lm(data=web_recaps%>%filter(an_B%in%c(1991,1992,1994,1996)), poids~age))
summary(lm(data=web_recaps%>%filter(an_B%in%c(1991,1992,1994,1996)), poids~age*mismatch))
plot(lm(data=web_recaps%>%filter(an_B%in%c(1991,1992,1994,1996)), poids~age*mismatch))



summary(lm(data=web_recaps%>%filter(an_B%in%c(1991,1992,1994,1996)), poids~age*mismatch))
summary(lm(data=web_recaps%>%filter(an_B%in%c(1991,1992,1994,1996), event=='B'), poids~age*mismatch))

plot(lm(data=web_recaps%>%filter(an_B%in%c(1991,1992,1994,1996), event=='B',NIPO_B!='963827'), poids~age*mismatch))
summary(lm(data=web_recaps%>%filter(an_B%in%c(1991,1992,1994,1996), event=='B',NIPO_B!='963827'), poids~age*mismatch))


ggplot(data=web_recaps%>%filter(an_B%in%c(1991,1992,1994,1996), event=='B',NIPO_B!='963827')%>%mutate(mismatch_cat=ifelse(mismatch<7,'low','high')), 
       aes(y=poids,x=age, col=mismatch_cat))+
  geom_point()+
  geom_smooth(method=lm)

#Create relative date of peak plant quality
measures_wbtg$peakN_0<-measures_wbtg$peakN-min(measures_wbtg$peakN)









#Annual hatch date on Bylot
hatch<-read_csv2(file='juvmismatch/data/mean_hatch_bylot.csv')%>%
  mutate(hatch_yday=yday(date(as.POSIXct(strptime(paste(year,hatch_month,hatch_day,sep='-'), "%Y-%m-%d")))))%>%
  dplyr::select(year, hatch_yday)

#Annual NDVI50 date on study area
peakN_dat<-readRDS(file='juvmismatch/data/peakN_avhrr_FL.RDS')%>%
  mutate(an_B=year)

#Annual fall snow onset on study area
snow_onset<-read_delim(file='juvmismatch/data/Snow-onset-date-true.txt', delim=';')%>%
  dplyr::rename(year1=year, year=year.fall)%>%
  left_join(peakN_dat, by='year')

#Nipos of birds to be excluded because of errors in the database
load('juvmismatch/data/NIPOS_to_exclude.RData')

#Banding data
band.raw<-read_csv2("juvmismatch/data/allBAND.txt", col_names=T,  col_types = 'ddccccccccnnnncddcnnddddddccnnnnnncc')%>%
  filter(NIPO_B %!in% exclude$NIPO_B)

#Webtag data
info.wbtg <- read_csv2("juvmismatch/data/infoWEBTAGS.txt", col_names=T,  col_types = 'nccnccccccccnnnndddddnncccc')%>%
  dplyr::rename(webtag_IDFK=webtag_ID)

#Merge these two datasets
webtags <- band.raw%>%
  filter(!is.na(webtag_IDFK))%>%
  inner_join(info.wbtg,by='webtag_IDFK')%>%
  filter(!is.na(poids_B),
         !is.na(tete_B),
         !is.na(culmen_B),
         !is.na(prim9_B),
         !is.na(tarseO_B))%>%
  dplyr::select(NIPO_B,injection_B,webtag_IDFK,dat_B,mo_B,an_B,sexe_B,aile.B=aile_B,prim9.B=prim9_B,tete.B=tete_B,culmen.B=culmen_B,tarseO.B=tarseO_B,poids_B,an_W,jour_julien_W,date_W,mois_W, culmen_W,tete_W,tarseO_W,poids_W,survie_W,age_B)%>%
  mutate(date.B=paste(an_B,mo_B,dat_B,sep='-'))%>%
  mutate(julian.date.B=yday(date(as.POSIXct(strptime(date.B, "%Y-%m-%d")))))%>%
  filter(julian.date.B<240,  #remove those caught in fall
         age_B==4,           #Remove webtags caught once birds were adults
         an_B==an_W) %>%     #Make sure they were banded on the same year they were born
  mutate(age.at.B= julian.date.B-jour_julien_W)

webtags_N<-webtags%>%
  right_join(snow_onset, by='an_B')

measures_wbtg<-webtags_N%>%
  dplyr::select(an_B,sexe_B,prim9.B,tete.B,culmen.B,tarseO.B,poids_B,an_W,age.at.B, julian.date.B,peakN,snow.onset)%>%
  filter(an_W==an_B)%>%
  mutate(mismatch.all=(julian.date.B-age.at.B)-peakN)%>%
  mutate(mismatch.cat2=ifelse(mismatch.all<10,'mismatch < 10 jours','mismatch > 10 jours'))%>%
  mutate(peakN.cat=ifelse(peakN<178,'early','late'))%>%
  mutate(mismatch.cat=ifelse(mismatch.all<5,'1. mismatch: < 5 jours',ifelse(mismatch.all<10,'2. mismatch: 5 à 9 jours','3. mismatch: 10+ jours')))

hist(measures_wbtg$peakN)


# Data transformations ====

#Compute overall size index for goslings (to compute growth curve)
#Principal components analysis of available skeletal measurements
pp_size<-princomp(measures_wbtg[,c('tarseO.B','culmen.B','tete.B')],cor=TRUE)
pp_size$loadings
summary(pp_size)

#Put PC1 scores into dataset
measures_wbtg$PC1<-pp_size$scores[,1]

#Create relative date of peak plant quality
measures_wbtg$peakN_0<-measures_wbtg$peakN-min(measures_wbtg$peakN)


#Size explains 72% of variation in weight 
summary(lm(data=measures_wbtg, poids_B~PC1))


library(lme4)

lmer_growth_ms_pheno_sc<-lmer(data=measures_wbtg, PC1~scale(age.at.B)*scale(mismatch.all)+scale(peakN)+scale(age.at.B):scale(peakN)+(1|an_B))
lmer_growth_ms_only<-lmer(data=measures_wbtg, PC1~scale(age.at.B)*scale(mismatch.all)+(1|an_B))
lm_growth_ms_only<-lm(data=measures_wbtg, PC1~scale(age.at.B)*scale(mismatch.all))


lmer_growth_ms_pheno<-lmer(data=measures_wbtg, PC1~(age.at.B)*(mismatch.all)+(peakN_0)+(age.at.B):(peakN_0)+(1|an_B))
lmer_growth_ms_only<-lmer(data=measures_wbtg, PC1~(age.at.B)*(mismatch.all)+(1|an_B))
lm_growth_ms_only<-lm(data=measures_wbtg, PC1~(age.at.B)*(mismatch.all))


plot(lmer_growth_ms_pheno)
summary(lmer_growth_ms_pheno)
confint(lmer_growth_ms_pheno)

plot(lmer_growth_ms_only)
summary(lmer_growth_ms_only)
confint(lmer_growth_ms_only)

plot(lm_growth_ms_only)
summary(lm_growth_ms_only)
confint(lm_growth_ms_only)

resids_size_age<-residuals(lm(data=measures_wbtg,PC1~age.at.B))
resids_size_pheno<-residuals(lm(data=measures_wbtg,PC1~peakN_0))


resids_weight_age<-residuals(lm(data=measures_wbtg,poids_B~age.at.B))
resids_size_pheno<-residuals(lm(data=measures_wbtg,PC1~peakN_0))


measures_wbtg$resid_size_age<-resids_size_age
measures_wbtg$resid_weight_age<-resids_weight_age+mean(measures_wbtg$poids_B)
measures_wbtg$resid_size_pheno<-resids_size_pheno



measures_wbtg<-measures_wbtg%>%
  mutate(time.av=snow.onset-(julian.date.B-age.at.B))



ggplot(data = measures_wbtg, aes(x=time.av, y=mismatch.all))+
  geom_point()+
  geom_smooth(method=lm)


ggplot(data = measures_wbtg, aes(x=time.av, y=peakN))+
  geom_point()+
  geom_smooth(method=lm)


cor(x = measures_wbtg$time.av, y= measures_wbtg$mismatch.all)

summary(lm(data=measures_wbtg, resids_size_age~mismatch.all))
summary(lm(data=measures_wbtg, resids_weight_age~mismatch.all))

summary(lmer(data=measures_wbtg, poids_B~age.at.B+(1|an_B)))
summary(lmer(data=measures_wbtg, resids_weight_age~mismatch.all+(1|an_B)))

df<-data.frame(y=ranef(lmer(data=measures_wbtg, resids_weight_age~mismatch.all+(1|an_B)))$an_B$"(Intercept)", x=peakN_dat%>%filter(year>1990)%>%pull(peakN))

ggplot(data=df,aes(x=x,y=y))+
  geom_point()+
  geom_smooth(method=lm)


ggplot(measures_wbtg, aes(x=mismatch.all, y=resid_weight_age))+
  geom_point()+
  geom_smooth(method=lm)


measures_wbtg


#Corrected vs uncorrected for pheno
ggplot(data=measures_wbtg,
       aes(y=mismatch.all, x=peakN))+
  geom_point()


cor.test(measures_wbtg$mismatch.all, measures_wbtg$peakN)
summary(lm(data=measures_wbtg, PC1~mismatch.all))
summary(lm(data=measures_wbtg, resids_size_pheno~mismatch.all))
summary(lm(data=measures_wbtg, PC1~mismatch.all+peakN))



lm_size_ms_pheno<-lm(data=measures_wbtg, PC1~mismatch.all+peakN)
lm_size_ms<-lm(data=measures_wbtg, PC1~mismatch.all)
summary(lm_size_ms_pheno)
summary(lm_size_ms)

lm_size_ms_pheno<-lm(data=measures_wbtg, resids_size_age~mismatch.all+peakN)
lm_size_ms<-lm(data=measures_wbtg, resids_size_age~mismatch.all)
summary(lm_size_ms_pheno)
summary(lm_size_ms)

lm_size_ms_pheno_age<-lm(data=measures_wbtg, PC1~age.at.B+mismatch.all+peakN)
lm_size_ms_age<-lm(data=measures_wbtg, PC1~age.at.B+mismatch.all)
summary(lm_size_ms_pheno_age)
summary(lm_size_ms_age)

vcov(lm_size_ms_pheno_age)

cor.test(measures_wbtg$mismatch.all,measures_wbtg$peakN)
newdata.preds<-expand.grid(mismatch.all=sort(unique(measures_wbtg$mismatch.all)),peakN=c(170,175,180,185,190))
newdata.preds$fit<-predict(lm_size_ms_pheno, newdata=newdata.preds, se.fit=F)
newdata.preds$se<-predict(lm_size_ms_pheno, newdata=newdata.preds, se.fit=T)$se


newdata.preds.ms<-expand.grid(mismatch.all=sort(unique(measures_wbtg$mismatch.all)), peakN=180)
newdata.preds.ms$fit<-predict(lm_size_ms, newdata=newdata.preds.ms, se.fit=F)
newdata.preds.ms$se<-predict(lm_size_ms, newdata=newdata.preds.ms, se.fit=T)$se


#With size corrected for age
ggplot(data=newdata.preds,
       aes(y=fit,
           x=mismatch.all))+
  #geom_line()+
  geom_jitter(data=measures_wbtg,aes(x=mismatch.all,y=resid_size_age,col=peakN))+
  geom_smooth(data=measures_wbtg,aes(x=mismatch.all,y=resid_size_age,col=peakN), method=lm, se=F)+
  #scale_y_continuous(name='size index')+
geom_line(data=newdata.preds.ms,aes(x=mismatch.all,y=fit))




ggplot(data=measures_wbtg,
       aes(x=mismatch.all,
           y=PC1,
           col=mismatch.cat2))+
  geom_jitter()+
  geom_smooth(method=lm)

ggplot(data=measures_wbtg,
       aes(x=age.at.B,
           y=PC1,
           col=mismatch.cat2))+
  geom_jitter()+
  geom_smooth(method=lm)+
  facet_wrap(~peakN.cat)


ggplot(data=measures_wbtg,
       aes(x=mismatch.all,
           y=PC1,
           col=peakN))+
  geom_point()+
  geom_smooth(method=lm)




measures_age_at227<-measures_wbtg%>%
  mutate(diff_Band_227=227-julian.date.B)%>%
  mutate(age227=age.at.B+diff_Band_227)

ggplot(data=measures_age_at227,
       aes(y=age227,
           x=peakN,
           col=factor(an_B)))+
  geom_jitter(alpha=0.3)+
  geom_smooth(method=lm, formula=y~x)



ggplot(data=measures_age_at227,
       aes(y=mismatch.all,
           x=peakN,
           col=age227))+
  geom_jitter(alpha=0.3)+
  geom_smooth(method=lm, formula=y~x)





summary(lm(data=measures_wbtg, PC1~mismatch.all+peakN_0+age.at.B))
summary(lm(data=measures_wbtg, PC1~mismatch.all*age.at.B))

summary(lm(data=measures_wbtg, resids_size_age~peakN_0))



measures_age_at227

ggplot(data=measures_age_at227,
       aes(y=PC1,
           x=mismatch.all,
           col=peakN))+
  geom_jitter(alpha=0.3)+
  geom_smooth(method=lm, formula=y~x)




e<-2.71828

max.size=10
age=1:50
size=sqrt(3.1416)/2*age
c=0.1
age=1:50

size=10*2.71^(-4*2.71^(-0.1*age))
plot(size~age)
ggplot(data=measures_wbtg,
       aes(y=resids_size_age,
           x=mismatch.all,
           col=age.at.B))+
  geom_point()+
  geom_smooth(method=lm)

#Check corr raneff year vs. pheno
peakN_dat$raneff_lmer_ms<-c(NA,ranef(lmer_growth_ms_only)$an_B$`(Intercept)`)
peakN_dat$raneff_lmer_ms_ph<-c(NA,ranef(lmer_growth_ms_pheno)$an_B$`(Intercept)`)


check<-measures_wbtg%>%
  left_join(peakN_dat, by='an_B')%>%
  group_by(an_B)%>%
  dplyr::summarize(mean.ms=mean(mismatch.all), raneff_lmer_ms=mean(raneff_lmer_ms))


ggplot(check, aes(x=raneff_lmer_ms, y=mean.ms))+
  geom_point()+
  geom_smooth(method=lm)




ggplot(peakN_dat, aes(y=raneff_lmer_ms,x=peakN))+
  geom_point()+
  geom_smooth(method=lm)

ggplot(peakN_dat, aes(y=raneff_lmer_ms_ph,x=peakN))+
  geom_point()+
  geom_smooth(method=lm)

ranef(lm_growth_ms_only)



ggplot(data=measures_wbtg,
       aes(x=age.at.B,
           y=PC1,
           color=mismatch.cat))+
  geom_point()+
  geom_smooth(method='lm', se=F)+
  scale_y_continuous(name='Size index (PC1: culmen+tarse+tete')+
  scale_x_continuous(name='Age au baguage')
facet_wrap(~peakN.cat)



ggplot(data=measures_wbtg,
       aes(x=age.at.B))+
  geom_bar()+
  facet_wrap(~mismatch.cat,nrow=3)


#Compute relative mass for each individual (mean weight + residuals of PC1)
reg_PCA_weight<-lm(poids_B~PC1, data=measures_wbtg)
plot(reg_PCA_weight)
summary(reg_PCA_weight)
measures_wbtg$weight_size<-residuals(reg_PCA_weight)+mean(measures_wbtg$poids_B) #This is mass corrected for size



measures_age_at227<-measures_wbtg%>%
  mutate(diff_Band_227=227-julian.date.B)%>%
  mutate(age227=age.at.B+diff_Band_227)




lm1<-lm(measures_age_at227, formula= PC1~age227)

summary(lm1)


check<-measures_age_at227
check$resid_age<-residuals(lm1)


ggplot(check,aes(y=resid_age, x=peakN))+
  geom_point()+
  geom_smooth(method=lm)



summary(lm(check, formula=resid_age~peakN))
summary(lm(measures_age_at227, formula=PC1~age227*peakN))


ggplot(measures_age_at227, aes(x=peakN, y=mismatch.all))+
  geom_point()




#Same models with weight corrected for size
lmer_weight_S_ms_pheno<-lmer(data=measures_wbtg, weight_size~scale(age.at.B)*scale(mismatch.all)+scale(peakN)+scale(age.at.B):scale(peakN)+(1|an_B))
lmer_weight_S_ms_only<-lmer(data=measures_wbtg, weight_size~scale(age.at.B)*scale(mismatch.all)+(1|an_B))
lm_weight_S_ms_only<-lm(data=measures_wbtg, weight_size~scale(age.at.B)*scale(mismatch.all))

plot(lmer_weight_S_ms_pheno)
summary(lmer_weight_S_ms_pheno)
confint(lmer_weight_S_ms_pheno)

plot(lmer_weight_S_ms_only)
summary(lmer_weight_S_ms_only)
confint(lmer_weight_S_ms_only)

plot(lm_weight_S_ms_only)
summary(lm_weight_S_ms_only)
confint(lm_weight_S_ms_only)



ggplot(measures_wbtg, aes(x=age.at.B,y=weight_size, col=mismatch.cat))+
  geom_point()+
  geom_smooth(method=lm)

#Check raneff weight
Ndat_ranef_wt<-peakN_dat
Ndat_ranef_wt$raneff_lmer_ms<-c(NA,ranef(lmer_weight_S_ms_only)$an_B$`(Intercept)`)
Ndat_ranef_wt$raneff_lmer_ms_ph<-c(NA,ranef(lmer_weight_S_ms_pheno)$an_B$`(Intercept)`)


ggplot(Ndat_ranef_wt, aes(y=raneff_lmer_ms,x=peakN))+
  geom_point()+
  geom_smooth(method=lm)

ggplot(Ndat_ranef_wt, aes(y=raneff_lmer_ms_ph,x=peakN))+
  geom_point()+
  geom_smooth(method=lm)

ggplot(data=measures_wbtg,
       aes(x=age.at.B,
           y=weight_size,
           color=peakN))+
  geom_jitter(alpha=0.5)+
  geom_smooth(method='lm', se=F)+
  scale_y_continuous(name='Size index (PC1: culmen+tarse+tete)')+
  scale_x_continuous(name='Age au baguage')+
  facet_wrap(~mismatch.cat2)


# age of everyone at 15 august (d.227)

measures_age_at227<-measures_wbtg%>%
  mutate(diff_Band_227=227-julian.date.B)%>%
  mutate(age227=age.at.B+diff_Band_227)


ggplot(measures_age_at227, aes(x=peakN,y=age227, col=mismatch.cat2))+
  geom_jitter(alpha=0.5)+
  geom_smooth(method=lm)

ggplot(measures_age_at227, aes(x=peakN,y=age227))+
  geom_jitter(alpha=0.5)+
  geom_smooth(method=lm)

ggplot(measures_age_at227, aes(x=mismatch.all,y=age227, col=peakN))+
  geom_jitter(alpha=0.5)+
  geom_smooth(method=lm)

ggplot(measures_age_at227, aes(x=peakN,y=age227, col=mismatch.cat2))+
  geom_jitter(alpha=0.5)+
  geom_smooth(method=lm)



lm_age_pN<-lmer(data=measures_age_at227, age227~peakN+(1|an_B))
summary(lm_age_pN)
plot(lm_age_pN)
ranef(lm_age_pN)

lm_age_pN<-lm(data=measures_age_at227, age227~peakN)
summary(lm_age_pN)

lm_age_pN_ms<-lm(data=measures_age_at227, age227~peakN+mismatch.cat2)
summary(lm_age_pN_ms)


lm_age_ms<-lm(data=measures_age_at227, age227~mismatch.all)
summary(lm_age_ms)


#### Check growth curve shape ####

peakN_dat<-readRDS(file='juvmismatch/data/peakN_avhrr_FL.RDS')%>%
  mutate(an_B=year)


info.wbtg <- read_csv2("juvmismatch/data/infoWEBTAGS.txt", col_names=T,  col_types = 'nccnccccccccnnnndddddnncccc')%>%
  dplyr::rename(webtag_IDFK=webtag_ID)

band.raw<-read_csv2("juvmismatch/data/allBAND.txt", col_names=T,  col_types = 'ddccccccccnnnncddcnnddddddccnnnnnncc')%>%
  filter(NIPO_B %!in% exclude$NIPO_B)

# measures_day1 <- read_csv2("juvmismatch/data/infoWEBTAGS.txt", col_names=T,  col_types = 'nccnccccccccnnnndddddnncccc')%>%
#   dplyr::rename(webtag_IDFK=webtag_ID)%>%
#   filter(!is.na(culmen_W),
#          !is.na(tete_W),
#          !is.na(poids_W),
#          !is.na(tarseO_W))%>%
#   mutate(age=1)%>%
#   dplyr::select(ID=webtag_IDFK,year=an_W,jday=jour_julien_W,age,weight=poids_W,tete=tete_W,culmen=culmen_W,tarse=tarseO_W)

measures_day1 <- read_csv2("juvmismatch/data/infoWEBTAGS.txt", col_names=T,  col_types = 'nccnccccccccnnnndddddnncccc')%>%
  dplyr::rename(webtag_IDFK=webtag_ID)%>%
  filter(!is.na(culmen_W),
         !is.na(tete_W),
         !is.na(poids_W),
         !is.na(tarseO_W))%>%
  mutate(age=1)%>%
  dplyr::select(webtag_IDFK,an_W,doy_W=jour_julien_W,age,poids_W,tete_W,culmen_W,tarseO_W)


# webtags <- band.raw%>%
#   filter(!is.na(webtag_IDFK))%>%
#   inner_join(info.wbtg,by='webtag_IDFK')%>%
#   filter(!is.na(poids_B),
#          !is.na(tete_B),
#          !is.na(culmen_B),
#          !is.na(prim9_B),
#          !is.na(tarseO_B))%>%
#   dplyr::select(NIPO_B,injection_B,webtag_IDFK,dat_B,mo_B,an_B,sexe_B,aile.B=aile_B,prim9.B=prim9_B,tete.B=tete_B,culmen.B=culmen_B,tarseO.B=tarseO_B,poids_B,an_W,jour_julien_W,date_W,mois_W, culmen_W,tete_W,tarseO_W,poids_W,survie_W,age_B)%>%
#   mutate(date.B=paste(an_B,mo_B,dat_B,sep='-'))%>%
#   mutate(julian.date.B=yday(date(as.POSIXct(strptime(date.B, "%Y-%m-%d")))))%>%
#   filter(julian.date.B<240,  #remove those caught in fall
#          age_B==4,           #Remove webtags caught once birds were adults
#          an_B==an_W) %>%     #Make sure they were banded on the same year they were born
#   mutate(age.at.B= julian.date.B-jour_julien_W)%>%
#   inner_join(peakN_dat, by='an_B')%>%
#   mutate(mismatch.all=(julian.date.B-age.at.B)-peakN)%>%
#   mutate(mismatch.cat=ifelse(mismatch.all<5,'1',ifelse(mismatch.all<10,'2','3')))%>%
#   dplyr::select(ID=NIPO_B,year=an_B,jday=julian.date.B,age=age.at.B,weight=poids_B,tete=tete.B,culmen=culmen.B,tarse=tarseO.B, mismatch.cat)

#

web_recaps<-band.raw%>%
  mutate(date_B=paste(an_B,mo_B,dat_B,sep='-'))%>%
  mutate(doy_B=yday(date(as.POSIXct(strptime(date_B, "%Y-%m-%d")))))%>%
  inner_join(measures_day1,by='webtag_IDFK')%>%
  left_join(peakN_dat, by='an_B')%>%
  dplyr::select(NIPO_B, date_B, an_B, doy_B, tete_B, culmen_B, tarseO_B, poids_B, survie_B, an_W, doy_W, age_W=age, poids_W, tete_W, culmen_W, tarseO_W, peakN)




web_recaps$mo_B


webtags_ms<-webtags
webtags<-webtags%>%dplyr::select(-mismatch.cat)

measures_fall<-band.raw%>%
  mutate(date.B=paste(an_B,mo_B,dat_B,sep='-'))%>%
  mutate(julian.date.B=yday(date(as.POSIXct(strptime(date.B, "%Y-%m-%d")))))%>%
  filter(age_B==2,
         loc_B=='CAP',
         !is.na(culmen_B),
         !is.na(tete_B),
         !is.na(poids_B),
         !is.na(tarseO_B))%>%
  mutate(age=80)%>%
  dplyr::select(ID=PK_BAND,year=an_B,jday=julian.date.B,age,weight=poids_B,tete=tete_B,culmen=culmen_B,tarse=tarseO_B)

measures_fall_ms<-rbind(measures_fall,measures_fall,measures_fall)
measures_fall_ms$mismatch.cat=rep(c(1,2,3), each=nrow(measures_fall))
#Compute index of overall structural size 
all_juv_measures<-rbind(measures_day1,webtags,measures_fall)


#Principal components analysis of available skeletal measurements
pp_size<-princomp(all_juv_measures[,c('tarse','culmen','tete')],cor=TRUE)
pp_size$loadings

summary(pp_size)

all_juv_measures$PC1<-pp_size$scores[,1] 

#Put PC1 scores into dataset
pc1_dat<-all_juv_measures%>%
  dplyr::select(ID,PC1)

all_juv_measures_ms<-rbind(measures_day1_ms,webtags_ms,measures_fall_ms)

data_graph_size_ms<-all_juv_measures_ms%>%
  inner_join(pc1_dat, by='ID')



ggplot(data=all_juv_measures, aes(x=age,y=PC1))+
  geom_point(alpha=0.5)+
  geom_smooth(method=loess)



#Simulations croissance avec effet mismatch #### 

nesting<-read_csv2('juvmismatch/data/nestingGSG.csv')%>%
  mutate(nest_type=str_to_lower(`NEST TYPE`))%>%
  mutate(nest_type=ifelse(nest_type=='random plot/colony','colony',nest_type))


nesting_hatch_data<-nesting%>%
  filter(!str_detect(nest_type, pattern='manipulation'))%>%
  filter(str_detect(nest_type, pattern=c('colony','random plot')))%>%
  group_by(AN)%>%
  mutate(ECLO=as.numeric(ECLO))%>%
  select(AN,NO_TER,ECLO)

hatch_nesting<-nesting_hatch_data%>%
  group_by(AN)%>%
  dplyr::summarize(med_hatch=median(ECLO, na.rm=T))

e<-2.71828

max.size=10
age=1:50
size=sqrt(3.1416)/2*age
c=0.1

size=max.size*e^(-1*e^(-c*age))
size2=max.size*e^(-4*e^(-c*age))
size3=max.size*e^(-20*e^(-c*age))

plot(size~age, ylim=c(0,10))
points(size2~age, col='red')
points(size3~age, col='green')
abline(v=c(20,28))
abline(h=4)





