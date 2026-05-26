#R code from Bowen et al., 2018 (doi:10.1007/s00442-018-4192-5) adapted to lakes in the
#Greenland Water Isotope Database (GWID)
#Thomas 2026

#https://cran.r-project.org/web/packages/isoWater/vignettes/isoWater.html
library(devtools)
install_github("SPATIAL-Lab/isoWater@*release")
install.packages("tidyverse")
#to get this to work, I had to go to this website, download, and install RJags on my computer
#https://sourceforge.net/projects/mcmc-jags/
library(rjags)
library(isoWater)
library(tidyverse)

#load in data
GWID = read.csv('/Users/elizabeth/Documents/python/GWID/ForPublication/GWID_w_distances.csv')

#subset just the lake data, and clean it up
GWIDlake = subset(GWID, Type == 'Lake_or_pond')
#set any uncertainty value = NA (not reported in pub) to a reasonable uncertainty
GWIDlake$d2H_Analytical_SD[is.na(GWIDlake$d2H_Analytical_SD)]=0.5
GWIDlake$d2H_Analytical_SD[GWIDlake$d2H_Analytical_SD==0]=0.1
#set any uncertainty value = 0 (less than 0.01) to a reasonable uncertainty
GWIDlake$d18O_Analytical_SD[is.na(GWIDlake$d18O_Analytical_SD)]=0.1
GWIDlake$d18O_Analytical_SD[GWIDlake$d18O_Analytical_SD==0]=0.01
#remove rows that don't have d2H data
GWIDlake <- GWIDlake[!(is.na(GWIDlake$d2H)),]      
#remove rows that don't have d18O data
GWIDlake <- GWIDlake[!(is.na(GWIDlake$d18O)),]      

#Now bundle the data for your water sample as an “iso” data object using the 
#function iso(). Note that isoWater uses a bivariate normal distribution to 
#describe all water sample values; thus the parameters in an iso object 
#include the H and O isotope values, their 1 standard deviation uncertainties, 
#and the error covariance for H and O. For measured sample values the 
#covariance might be expected to be zero (the default value in iso()), 
#but for many values (e.g., potential sample or source values estimated 
#from multiple measurements) the H and O error covariance will be substantial.

#we will analyze one of our lake water samples, and assume realistic
#values of analytical uncertainty and no error covariance
obs = iso(GWIDlake$d2H[1], GWIDlake$d18O[1], GWIDlake$d2H_Analytical_SD[1], GWIDlake$d18O_Analytical_SD[1])
obs = iso(GWIDlake$d2H, GWIDlake$d18O, GWIDlake$d2H_Analytical_SD, GWIDlake$d18O_Analytical_SD)
#replace zero uncertainty with some uncertainty
obs$Hsd[obs$Hsd == 0] <- 0.01
obs$Osd[obs$Osd == 0] <- 0.01

#Lastly, we need to provide a prior distribution for the evaporation line 
#slope, which is represented as a univariate normal distribution with mean 
#and standard deviation parameters. These can be tricky to estimate, but 
#there are number of papers out there that provide guidance, as well as 
#some tools and data products that might help.

#assumed value that is reasonable for lake water evaporation in this
#location/climate
slope = c(4, 0.5)

#With our inputs prepared, we can run the analysis using mwlSource().

mwls1 = mwlSource(obs, MWL=NULL, slope, ngens = 5e3)
mwls1$summary
plot(mwls1$results$source_d2H[1:2500], type = "l", ylim = range(mwls1$results$source_d2H))
lines(mwls1$results$source_d2H[2501:5000], col=2)
lines(mwls1$results$source_d2H[5001:7500], col=3)

#####
#--- GWID waters hypothesized source analysis ----
#####

prob_source_d18O = matrix(data = NA, nrow=nrow(GWIDlake), ncol = 7500)
prob_source_d2H = matrix(data = NA, nrow=nrow(GWIDlake), ncol = 7500)
prob_S = matrix(data = NA, nrow=nrow(GWIDlake), ncol = 7500)
prob_E = matrix(data = NA, nrow=nrow(GWIDlake), ncol = 7500)

for(i in 1:nrow(GWIDlake)){
  obs = iso(GWIDlake$d2H[i], GWIDlake$d18O[i], GWIDlake$d2H_Analytical_SD[i], GWIDlake$d18O_Analytical_SD[i])
  
  #hypothesized slope value (slope, sd)
  hslope = c(4, 0.5)
  
  #run analysis for site and store conditional probability for each draw
  prob_site = mwlSource(obs, MWL=NULL, hslope,ngens=5e4)
  prob_source_d18O[i,] = prob_site$results$source_d18O
  prob_source_d2H[i,] = prob_site$results$source_d2H
  prob_S[i,] = prob_site$results$S
  prob_E[i,] = prob_site$results$E
}

#Calculate quantile distribution of results
d18Oprobs = t(apply(prob_source_d18O,1,quantile,probs = c(0.05,0.25,0.5,0.75,0.95)))
d2Hprobs = t(apply(prob_source_d2H,1,quantile,probs = c(0.05,0.25,0.5,0.75,0.95)))
Sprobs = t(apply(prob_S,1,quantile,probs = c(0.05,0.25,0.5,0.75,0.95)))
Eprobs = t(apply(prob_E,1,quantile,probs = c(0.05,0.25,0.5,0.75,0.95)))

#make some plots to check the results
plot(GWIDlake$d18O,Sprobs[,3])
plot(d2Hprobs[,1],d18Oprobs[,1])
plot(GWIDlake$distance_to_coast_km,d18Oprobs[,3])
plot(GWIDlake$distance_to_coast_km,GWIDlake$d18O)
plot(GWIDlake$distance_to_coast_km,Eprobs[,3])

#save probabilities to GWID data frame
GWIDlake$d18O_source_5th = d18Oprobs[,1]
GWIDlake$d18O_source_25th = d18Oprobs[,2]
GWIDlake$d18O_source_50th = d18Oprobs[,3]
GWIDlake$d18O_source_75th = d18Oprobs[,4]
GWIDlake$d18O_source_95th = d18Oprobs[,5]

GWIDlake$d2H_source_5th = d2Hprobs[,1]
GWIDlake$d2H_source_25th = d2Hprobs[,2]
GWIDlake$d2H_source_50th = d2Hprobs[,3]
GWIDlake$d2H_source_75th = d2Hprobs[,4]
GWIDlake$d2H_source_95th = d2Hprobs[,5]

GWIDlake$E_5th = Eprobs[,1]
GWIDlake$E_25th = Eprobs[,2]
GWIDlake$E_50th = Eprobs[,3]
GWIDlake$E_75th = Eprobs[,4]
GWIDlake$E_95th = Eprobs[,5]

#write the results to file for storage
write.csv(GWIDlake, "/Users/elizabeth/Documents/Projects/GRate/ModernWater/GreenlandWater_R/GWIDlake_source.csv", row.names=FALSE)


#write those conditional probs to file for storage!
write.csv(d18Oprobs, "/Users/elizabeth/Documents/Projects/GRate/ModernWater/GreenlandWater_R/GWID_source_d18O.csv", row.names=FALSE)
write.csv(d2Hprobs, "/Users/elizabeth/Documents/Projects/GRate/ModernWater/GreenlandWater_R/GWID_source_d2H.csv", row.names=FALSE)
write.csv(Sprobs, "/Users/elizabeth/Documents/Projects/GRate/ModernWater/GreenlandWater_R/GWID_S.csv", row.names=FALSE)
write.csv(Eprobs, "/Users/elizabeth/Documents/Projects/GRate/ModernWater/GreenlandWater_R/GWID_E.csv", row.names=FALSE)

#read 'em back in if you need to re-plot or analyze
prob = read.csv("/Users/elizabeth/Documents/Projects/GRate/ModernWater/GreenlandWater_R/GWIDlake_source.csv")

write.csv(GWIDlake, "/Users/elizabeth/Documents/python/GWID/GWIDlake_source_20251210.csv", row.names=FALSE)
