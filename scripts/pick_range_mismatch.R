setwd('~/recherche/these_FL/chap5/juvmismatch/analysis/analyse_reduite_no_mismatch')
all.data<-readRDS("./data_reduced_analysis.RDS")

#Annual date of peak nitrogen in plants
pheno<-all.data$N.dat

# Compute time of first capture for each individual
get.first <- function(x) min(which(x!=0))
f.all <- apply(all.data$capt.hist.final[2:31], 1, get.first)

#Ientify ID of birds marked on last occasion and remove them as they are not informative for survival analysis
marked.last.occ<-which(f.all==30)
goose.data<-all.data$capt.hist.final[-marked.last.occ,]

goose.data.juv<-goose.data[which(goose.data$ageB=='juv'),]


library(ggplot2)

ggplot(data=goose.data.juv, aes(y=mismatch.all,x=peakN,col=factor(year)))+
  geom_jitter(alpha=0.1)+
  coord_cartesian(ylim=c(-10,35),xlim=c(168,195))

ggplot(data=reduced_data2, aes(y=mismatch.all,x=peakN,col=factor(year)))+
  geom_jitter(alpha=0.1)+
  coord_cartesian(ylim=c(-10,35),xlim=c(168,195))

library(tidyverse)

goose.data.juv%>%
  filter(mismatch.all%in%c(16:20))->reduced_data

reduced_data%>%
  group_by(year)%>%
  dplyr::summarize(n=n())%>%
  filter(n>100)%>%
  pull(year)->years_selected


reduced_data%>%
  filter(year%in%years_selected)->reduced_data2

max(reduced_data2$peakN)-min(reduced_data2$peakN)


data.juv.noMS<-reduced_data2
goose.data.ad<-goose.data[which(goose.data$ageB=='ad'),]

all.data.noMS<-list(capt.hist.final=bind_rows(data.juv.noMS,goose.data.ad),N.dat=pheno)

#saveRDS(all.data.noMS, file='./data_reduced_analysis_xx-xx.RDS')
#4-8-->17;5878
#5-9-->17;5503
#6-10-->13;5680
#7-11-->16;5680
#8-12-->16;5776
#9-13-->16;5995
#10-14-->12
#11-15-->12
#12:16-->16;7557 #I tink this one for now but lets think about it further.
#13-17-->12
#16-20-->12;7240, 16 years
