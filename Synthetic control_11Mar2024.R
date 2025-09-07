#install.packages("Synth")
library(readxl) 
library(plyr)
library(data.table)
library(lubridate) 
library(tidyverse)
library(survival)
library(AdhereR)
library(ggpubr)
library(parallel)
library(arsenal)
library(broom)
library(multcomp)
library(nlme)
library(dplyr)
library(geofacet)
library(grid)
library(Synth)
library(ggplot2)

# dat_folder = ""
# figure_folder = ""


################################################################################
# Data preparation 

filenames = list.files(paste(dat_folder,"Opioids\\All States\\",sep=''), full.names = TRUE)
filenames = filenames[2:52]
# create data file names to store the state data
datanames <- paste("State",seq(1,length(filenames),1),sep="")

# load data for each state
for (i in 1:length(datanames))
{
  assign(datanames[i],fread(filenames[i]))
}

# combine all data
df_all = mget(ls(pattern = "State.*"))
datall = bind_rows(df_all)
setorder(datall,state,month)
datall$time = rep(1:66,times=51)

sum(datall$total)
# 98,759,786 obs
sum(datall$flag7)
# 741,378

# Policy effective month
# AZ: 2018-04: time 25
# CA: 2019-01: time 34
# FL: 2018-07: time 28
# NJ: 2020-05: time 50
# NM: 2019-06: time 39
# OH: 2018-12: time 33
# RI: 2018-07: time 28
# VA: 2017-03: time 12
# VT: 2017-07: time 16
# WA: 2018-11: time 32

# KY: 2021-06: time 63
# AR: 2021-07: time 64
# SC: 2021-07: time 64
# CO: 2021-09: time 66


#datall$group <- ifelse(datall$state %in% c("AZ","CA","FL","NJ","NM","OH","RI","VA","VT","WA",
#                                   "KY","AR","SC","CO"),1,0)
datall$Year <- as.numeric(substr(datall$month,1,4))


# merge in the potential predictors for the co-dispensing rate
# merge in death data
death <- fread(paste(dat_folder,"Other\\Death\\DeathY2016_2021.csv",sep=''))
withod <- merge(datall,death, by=c("state","Year"),all.x=TRUE)

# merge in opioid dispensing 
opioid <- fread(paste(dat_folder,"Other\\Opioid dispensing\\State Opioid Dispensing Rates_rev.csv",sep=''))
withopioid <- merge(withod, opioid, by=c("state","State","Year"), all.x=TRUE)
# fix the FIP number
withopioid <- withopioid[,-11]
fip <- unique(opioid[,c("state","STATE_FIPS")])
withopioid2 <- merge(withopioid, fip, by=c("state"), all.x=TRUE)

# merge in ACS data
acs <- fread(paste(dat_folder,"Other\\ACS\\ACS5Y2020.csv",sep=''))
withpredictors <- merge(withopioid2, acs, by=c("state","State"), all.x=TRUE)
# this dataset has all the information for both states with and without mandates

table(withpredictors$state); length(unique(withpredictors$state))
  
# control pool
#dat.control <- withpredictors[withpredictors$group==0,]
#length(unique(dat.control$state))
# 37 states in the control pool 


################################################################################

# Function to generate synthetic control and make plot
syn_generator <- function(STATE, EXCLUDE.STATE, MONTH){

target.state <- withpredictors[!(withpredictors$state %in% EXCLUDE.STATE),]
# double check
length(unique(target.state$state))==51-length(EXCLUDE.STATE)


# exclude one month on, two months before and two months after
target.state$implement.month <- MONTH
target.state$ab <- abs(target.state$time-target.state$implement.month)
select.state <- target.state[target.state$ab<=12 & target.state$ab>=3,]
# double check
nrow(select.state) == 20*length(unique(target.state$state))

select.state$group = ifelse(select.state$state==STATE,1,0)
# double check
table(select.state$group);table(select.state$state)

# create outcome variable 
select.state$prop7_p1000 <- select.state$prop7*10


# data preparation for generating synthetic control 
dataprep_out <- dataprep(
  foo = select.state,
  predictors = c("Male", "Median_age", "White", "Hispanic_Latino","Percent_insured","Opioid_od"),
  dependent = "prop7_p1000",
  unit.variable = "STATE_FIPS",
  time.variable = "time",
  treatment.identifier = STATE,
  controls.identifier = unique(select.state$state[-which(select.state$state == STATE)]),
  time.predictors.prior = min(select.state$time):(min(select.state$time)+9),
  time.optimize.ssr = min(select.state$time):(min(select.state$time)+9),
  time.plot = unique(select.state$time),
  unit.names.variable = "state"
) 


synth_out <- synth(
  data.prep.obj = dataprep_out
)

# FIGURE: REAL VS SYNTH
synth_group <- dataprep_out$Y0 %*% synth_out$solution.w

# save the data
state_syn <- data.frame(state=rep(STATE, times=20),
                        state.dat=dataprep_out$Y1,
                        synth.dat=synth_group)
names(state_syn)=c("state","state.dat","synth.dat")
fwrite(state_syn, paste(dat_folder,"Synthetic controls\\SynControls2_",STATE,".csv",sep=''))


svg(paste(figure_folder, "SynControl\\SynControlPlot2_",STATE,".svg",sep=''),
    width=14, height=6, pointsize=18.5)
plot(unique(select.state$time), dataprep_out$Y1,
     ylim=c(0,62),
     cex.axis=0.9,
     las=2,
     #ylab="Naloxone co-dispensed per 1,000 opioid prescriptions",
     ylab=' ',xlab=' ',
     #xlab="Pre-mandate period (month)                                         Post-mandate period (month)",
     pch=20,
     col="cyan4",
     xaxt="n",
     frame.plot=FALSE)
lines(unique(select.state$time)[1:10], dataprep_out$Y1[1:10],col="cyan4")
lines(unique(select.state$time)[11:20], dataprep_out$Y1[11:20],col="cyan4")

# Add x-axis year labels
axis(1, at=c(min(select.state$time):(min(select.state$time)+11),
             (min(select.state$time)+13):(min(select.state$time)+24)), 
     labels=c(12:1,1:12), cex.axis=0.9)

# Label the policy change
segments((min(select.state$time)+12),0,(min(select.state$time)+12),58, lty=2,lwd=2)

# Add in the points for the control
points(unique(select.state$time),synth_group,
       col="darkgoldenrod2",
       pch=20)
lines(unique(select.state$time)[1:10], synth_group[1:10],col="darkgoldenrod2")
lines(unique(select.state$time)[11:20], synth_group[11:20],col="darkgoldenrod2")

# Add in a legend
text(x=(min(select.state$time)+12), y=61, "Mandate time")
text(min(select.state$time), y=61, STATE)
dev.off()

}


# AZ: 2018-04: time 25
# CA: 2019-01: time 34
# FL: 2018-07: time 28
# NJ: 2020-05: time 50
# NM: 2019-06: time 39
# OH: 2018-12: time 33
# RI: 2018-07: time 28
# VA: 2017-03: time 12
# VT: 2017-07: time 16
# WA: 2018-11: time 32

syn_generator(STATE="VT",EXCLUDE.STATE=c("VA","AZ","FL","RI"), MONTH=16)
syn_generator(STATE="AZ",EXCLUDE.STATE=c("VA","VT","FL","RI","WA","OH","CA"), MONTH=25)
syn_generator(STATE="FL",EXCLUDE.STATE=c("VA","VT","AZ","RI","WA","OH","CA","NM"), MONTH=28)
syn_generator(STATE="RI",EXCLUDE.STATE=c("VA","VT","AZ","FL","WA","OH","CA","NM"), MONTH=28)
syn_generator(STATE="WA",EXCLUDE.STATE=c("VA","VT","AZ","FL","RI","OH","CA","NM"), MONTH=32)
syn_generator(STATE="OH",EXCLUDE.STATE=c("VA","VT","AZ","FL","RI","WA","CA","NM"), MONTH=33)
syn_generator(STATE="CA",EXCLUDE.STATE=c("VA","VT","AZ","FL","RI","WA","OH","NM"), MONTH=34)
syn_generator(STATE="NM",EXCLUDE.STATE=c("VA","VT","AZ","FL","RI","WA","OH","CA","NJ"), MONTH=39)
syn_generator(STATE="NJ",EXCLUDE.STATE=c("VA","VT","AZ","FL","RI","WA","OH","CA","NM"),MONTH=50)


######################################
# Model VA since it has one month less


target.VA <- withpredictors[!(withpredictors$state=="VT"),]
# double check
length(unique(target.VA$state))

# exclude one month on, two months before and two months after
target.VA$implement.month <- 12
target.VA$ab <- abs(target.VA$time-target.VA$implement.month)
target.VA <- target.VA[target.VA$ab<=12 & target.VA$ab>=3,]
table(target.VA$state);table(target.VA$month)

target.VA$group = ifelse(target.VA$state=="VA",1,0)
# double check
table(target.VA$group);table(target.VA$state)

# create outcome variable 
target.VA$prop7_p1000 <- target.VA$prop7*10

# data preparation for generating synthetic control 
dataprep_out_VA <- dataprep(
  foo = target.VA,
  predictors = c("Male", "Median_age", "White", "Hispanic_Latino","Percent_insured","Opioid_od"),
  dependent = "prop7_p1000",
  unit.variable = "STATE_FIPS",
  time.variable = "time",
  treatment.identifier = "VA",
  controls.identifier = unique(target.VA$state[-which(target.VA$state == "VA")]),
  time.predictors.prior = min(target.VA$time):(min(target.VA$time)+8),
  time.optimize.ssr = min(target.VA$time):(min(target.VA$time)+8),
  time.plot = unique(target.VA$time),
  unit.names.variable = "state"
) 


synth_out_VA <- synth(
  data.prep.obj = dataprep_out_VA
)

# FIGURE: REAL VS SYNTH
synth_group <- dataprep_out_VA$Y0 %*% synth_out_VA$solution.w

# save the data
state_syn_VA <- data.frame(state=rep("VA", times=19),
                        state.dat=dataprep_out_VA$Y1,
                        synth.dat=synth_group)
names(state_syn_VA)=c("state","state.dat","synth.dat")
fwrite(state_syn_VA, paste(dat_folder,"Synthetic controls\\SynControls2_VA.csv",sep=''))


svg(paste(figure_folder, "SynControl\\SynControlPlot2_VA.svg",sep=''),
    width=14, height=6, pointsize=18.5)
plot(unique(target.VA$time), dataprep_out_VA$Y1,
     ylim=c(0,62),
     cex.axis=0.9,
     las=2,
     #ylab="Naloxone co-dispensed per 1,000 opioid prescriptions",
     ylab=' ',xlab=' ',
     #xlab="Pre-mandate period (month)                                         Post-mandate period (month)",
     pch=20,
     col="cyan4",
     xaxt="n",
     frame.plot=FALSE)
lines(unique(target.VA$time)[1:9], dataprep_out_VA$Y1[1:9],col="cyan4")
lines(unique(target.VA$time)[10:19], dataprep_out_VA$Y1[10:19],col="cyan4")

# Add x-axis year labels
axis(1, at=c(min(target.VA$time):(min(target.VA$time)+10),
             (min(target.VA$time)+12):(min(target.VA$time)+23)), 
     labels=c(11:1,1:12), cex.axis=0.9)

# Label the policy change
segments((min(target.VA$time)+11),0,(min(target.VA$time)+11),58, lty=2,lwd=2)

# Add in the points for the control
points(unique(target.VA$time),synth_group,
       col="darkgoldenrod2",
       pch=20)
lines(unique(target.VA$time)[1:9], synth_group[1:9],col="darkgoldenrod2")
lines(unique(target.VA$time)[10:19], synth_group[10:19],col="darkgoldenrod2")

# Add in a legend
text(x=(min(target.VA$time)+11), y=61, "Mandate time")
text(min(target.VA$time), y=61, "VA")
dev.off()






                     