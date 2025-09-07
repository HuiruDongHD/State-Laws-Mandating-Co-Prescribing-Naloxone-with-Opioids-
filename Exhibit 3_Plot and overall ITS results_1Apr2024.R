library(car)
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

################################################################################
################################################################################
#                         ITS analysis                                         #


nal = fread("Naloxone naive records_all patients_10states_match CDC guideline 18Dec2023.csv")
sum(nal$total) #28823662

anxi = fread("Anxiolytic_all patients_10states_match CDC guideline 18Dec2023.csv")
sum(anxi$total) #28823662

# Set group variable and combine with control series
nal$group=1
anxi$group=0
dat.withcontrol = rbind(nal,anxi)
setorder(dat.withcontrol,state)

table(dat.withcontrol$state)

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


# Code variable "level"
dat.withcontrol$level=1
dat.withcontrol[state=="AZ" & time<25,]$level=0
dat.withcontrol[state=="CA" & time<34,]$level=0
dat.withcontrol[state=="FL" & time<28,]$level=0
dat.withcontrol[state=="NJ" & time<50,]$level=0
dat.withcontrol[state=="NM" & time<39,]$level=0
dat.withcontrol[state=="OH" & time<33,]$level=0
dat.withcontrol[state=="RI" & time<28,]$level=0
dat.withcontrol[state=="VA" & time<12,]$level=0
dat.withcontrol[state=="VT" & time<16,]$level=0
dat.withcontrol[state=="WA" & time<32,]$level=0


# Code variable "trend"
dat.withcontrol$trend=0
dat.withcontrol[state=="AZ" & time>=25,]$trend=dat.withcontrol[state=="AZ" & time>=25,]$time - 24
dat.withcontrol[state=="CA" & time>=34,]$trend=dat.withcontrol[state=="CA" & time>=34,]$time - 33
dat.withcontrol[state=="FL" & time>=28,]$trend=dat.withcontrol[state=="FL" & time>=28,]$time - 27
dat.withcontrol[state=="NJ" & time>=50,]$trend=dat.withcontrol[state=="NJ" & time>=50,]$time - 49
dat.withcontrol[state=="NM" & time>=39,]$trend=dat.withcontrol[state=="NM" & time>=39,]$time - 38
dat.withcontrol[state=="OH" & time>=33,]$trend=dat.withcontrol[state=="OH" & time>=33,]$time - 32
dat.withcontrol[state=="RI" & time>=28,]$trend=dat.withcontrol[state=="RI" & time>=28,]$time - 27
dat.withcontrol[state=="VA" & time>=12,]$trend=dat.withcontrol[state=="VA" & time>=12,]$time - 11
dat.withcontrol[state=="VT" & time>=16,]$trend=dat.withcontrol[state=="VT" & time>=16,]$time - 15
dat.withcontrol[state=="WA" & time>=32,]$trend=dat.withcontrol[state=="WA" & time>=32,]$time - 31


####################################################################
#        EXCLUDE 2 MONTHS BEFORE, 2 MONTHS AFTER, 1 MONTH ON       #
####################################################################


dat.approach1=dat.withcontrol
dat.approach1[, next_trend := shift(trend, 2, type="lead", fill = NA), by=c("state","group")] 


dat.approach1 = dat.approach1[(trend==0 & next_trend==0) | trend>3,]
dat.approach1$trend.rev = dat.approach1$trend
dat.approach1[trend>3,]$trend.rev = dat.approach1[trend>3,]$trend-3


# keep 10 max data points before/after the intervention; with the excluded 2 data points, would be 1 year before/after
# Exclude data points later than 10th post-intervention
dat.approach1.restrict10.1 = dat.approach1[trend.rev<=10,-c("next_trend")]

# reorder
setorder(dat.approach1.restrict10.1,state,-group,-time)
dat.approach1.restrict10.1[, n.obs := seq_len(.N), by = c("state","group","level")]

# Exclude data points earlier than 10th pre-intervention
dat.approach1.restrict10 = dat.approach1.restrict10.1[n.obs<=10,]

# order back
setorder(dat.approach1.restrict10,state,-group,time)
dat.approach1.restrict10 = dat.approach1.restrict10[,-c("trend","n.obs")]

# create new time variable
dat.approach1.restrict10[, time.rev := seq_len(.N), by = c("state","group")]
dat.approach1.restrict10[level==1,]$time.rev = dat.approach1.restrict10[level==1,]$time.rev+5

table(dat.approach1.restrict10$state)

# VA has one point less in the pre-mandate period, adjust the time variable
dat.approach1.restrict10[state=="VA",]$time.rev = dat.approach1.restrict10[state=="VA",]$time.rev+1

table(dat.approach1.restrict10$time.rev)

rm(nal,anxi,dat.approach1,dat.approach1.restrict10.1,dat.withcontrol)

################################################################################

# Make overall ITS result figure 

prop.mean = aggregate(dat.approach1.restrict10$prop7, by = list(dat.approach1.restrict10$group,dat.approach1.restrict10$time.rev), mean)
colnames(prop.mean) = c("group","time.rev","prop7")
setorder(prop.mean, group, time.rev)

prop.mean$level = ifelse(prop.mean$time.rev<=10, 0, 1)
prop.mean$trend.rev = ifelse(prop.mean$time.rev>10, prop.mean$time.rev-15,0)


summary(prop.mean$prop7)

model0 = gls(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
             data = prop.mean,
             method="ML")


# counterfactual line 
cf=rep(0,time=10)
for (i in 16:25){
  cf[i-15]=model0$coef[1] + model0$coef[2]*i + model0$coef[3]+model0$coef[4] + 
    model0$coef[5]*(i-15) + model0$coef[6]*i
}

point=rep(0,time=10)
lower=rep(0,time=10)
upper=rep(0, time=10)
for (i in 16:25){
  point[i-15]=tidy(confint(glht(model0, linfct = t(c(1,i,1,1,(i-15),i,0,0)))))$estimate[1]
  lower[i-15]=tidy(confint(glht(model0, linfct = t(c(1,i,1,1,(i-15),i,0,0)))))$conf.low[1]
  upper[i-15]=tidy(confint(glht(model0, linfct = t(c(1,i,1,1,(i-15),i,0,0)))))$conf.high[1]
}

summary(model0)


# Outputs for result tables
Result.table = function(mod) {
  pre.level = glht(mod, linfct = c("(Intercept) + 10*time.rev + group + 10*time.rev:group = 0"))
  pre.trend = glht(mod, linfct = c("time.rev + time.rev:group = 0"))
  post.level = glht(mod,linfct = c("(Intercept) + 16*time.rev + group + 16*time.rev:group + level + trend.rev + group:level + group:trend.rev = 0"))
  post.trend = glht(mod,linfct = c("time.rev + time.rev:group + trend.rev + group:trend.rev = 0"))
  level.change = glht(mod, linfct = c("level + group:level = 0"))
  trend.change = glht(mod, linfct = c("trend.rev + group:trend.rev = 0"))
  relative.level.change = glht(mod, linfct = c("group:level = 0"))
  relative.trend.change = glht(mod, linfct = c("group:trend.rev = 0"))
  newlist = list(summary(pre.level),confint(pre.level),
                 summary(pre.trend),confint(pre.trend),
                 summary(post.level),confint(post.level),
                 summary(post.trend),confint(post.trend),
                 
                 summary(level.change),confint(level.change),
                 summary(trend.change),confint(trend.change),
                 summary(relative.level.change),confint(relative.level.change),
                 summary(relative.trend.change),confint(relative.trend.change)
  )
  return(newlist)
}

Result.table(mod=model0)


# Additional results
counter.10=model0$coef[1] + model0$coef[2]*25 + model0$coef[3]+model0$coef[4] + 
  model0$coef[5]*10 + model0$coef[6]*25

fitted.10=model0$coef[1] + model0$coef[2]*25 + model0$coef[3]+model0$coef[4] + 
  model0$coef[5]*10 + model0$coef[6]*25 + model0$coef[7] + model0$coef[8]*10

dif.10 = glht(model0, linfct = c("group:level + group:trend.rev*10 = 0"))
confint(dif.10)   

dif.7 = glht(model0, linfct = c("group:level + group:trend.rev*7 = 0"))
confint(dif.7) 
dif.8 = glht(model0, linfct = c("group:level + group:trend.rev*8 = 0"))
confint(dif.8) 


################################################################################
# Read in the synthetic control data
dat_folder = "1_data\\Synthetic controls\\"

AZ = fread(paste(dat_folder,"SynControls2_AZ.csv",sep=''))
CA = fread(paste(dat_folder,"SynControls2_CA.csv",sep=''))
FL = fread(paste(dat_folder,"SynControls2_FL.csv",sep=''))
NJ = fread(paste(dat_folder,"SynControls2_NJ.csv",sep=''))
NM = fread(paste(dat_folder,"SynControls2_NM.csv",sep=''))
OH = fread(paste(dat_folder,"SynControls2_OH.csv",sep=''))
RI = fread(paste(dat_folder,"SynControls2_RI.csv",sep=''))
VA = fread(paste(dat_folder,"SynControls2_VA.csv",sep=''))
VT = fread(paste(dat_folder,"SynControls2_VT.csv",sep=''))
WA = fread(paste(dat_folder,"SynControls2_WA.csv",sep=''))

dat = rbind(AZ, CA, FL, NJ, NM, OH, RI, VT, WA, VA)
rm (AZ, CA, FL, NJ, NM, OH, RI, VA, VT, WA)

treat.group = dat[,c("state","state.dat")]
treat.group$group=1
treat.group$time.rev=c(rep(c(1:10,16:25),times=9),2:10,16:25)
treat.group$level=c(rep(c(rep(0,times=10),rep(1,times=10)),times=9),rep(0,times=9),rep(1,times=10))
treat.group$trend.rev=c(rep(c(rep(0, times=10),1:10),times=9),rep(0,times=9),1:10)
names(treat.group) = c("state","prop7","group","time.rev","level","trend.rev")

control.group = dat[,c("state","synth.dat")]
control.group$group=0
control.group$time.rev=c(rep(c(1:10,16:25),times=9),2:10,16:25)
control.group$level=c(rep(c(rep(0,times=10),rep(1,times=10)),times=9),rep(0,times=9),rep(1,times=10))
control.group$trend.rev=c(rep(c(rep(0, times=10),1:10),times=9),rep(0,times=9),1:10)
names(control.group) = c("state","prop7","group","time.rev","level","trend.rev")

dat.withcontrol = rbind(treat.group,control.group)
setorder(dat.withcontrol,state,-group,time.rev)


prop.mean.syn = aggregate(dat.withcontrol$prop7, by = list(dat.withcontrol$group,dat.withcontrol$time.rev), mean)
colnames(prop.mean.syn) = c("group","time.rev","prop7")
setorder(prop.mean.syn, group, time.rev)

# prep the variables for ITS analysis
prop.mean.syn$prop7 = prop.mean.syn$prop7/10
prop.mean.syn$level = ifelse(prop.mean.syn$time.rev<=10, 0, 1)
prop.mean.syn$trend.rev = ifelse(prop.mean.syn$time.rev>10, prop.mean.syn$time.rev-15,0)

rm(control.group, dat, dat.withcontrol, treat.group)



model.syn = gls(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
             data = prop.mean.syn,
             method="ML")

# counterfactual line 
cf.syn=rep(0,time=10)
for (i in 16:25){
  cf.syn[i-15]=model.syn$coef[1] + model.syn$coef[2]*i + model.syn$coef[3]+model.syn$coef[4] + 
    model.syn$coef[5]*(i-15) + model.syn$coef[6]*i
}


point.syn=rep(0,time=10)
lower.syn=rep(0,time=10)
upper.syn=rep(0, time=10)
for (i in 16:25){
  point.syn[i-15]=tidy(confint(glht(model.syn, linfct = t(c(1,i,1,1,(i-15),i,0,0)))))$estimate[1]
  lower.syn[i-15]=tidy(confint(glht(model.syn, linfct = t(c(1,i,1,1,(i-15),i,0,0)))))$conf.low[1]
  upper.syn[i-15]=tidy(confint(glht(model.syn, linfct = t(c(1,i,1,1,(i-15),i,0,0)))))$conf.high[1]
}

summary(model.syn)

# Outputs for result tables
Result.table(mod=model.syn)


# Additional results
counter.syn.10=model.syn$coef[1] + model.syn$coef[2]*25 + model.syn$coef[3]+model.syn$coef[4] + 
  model.syn$coef[5]*10 + model.syn$coef[6]*25
 
fitted.syn.10=model.syn$coef[1] + model.syn$coef[2]*25 + model.syn$coef[3]+model.syn$coef[4] + 
  model.syn$coef[5]*10 + model.syn$coef[6]*25 + model.syn$coef[7] + model.syn$coef[8]*10

dif.syn.10 = glht(model.syn, linfct = c("group:level + group:trend.rev*10 = 0"))
confint(dif.syn.10)   




# Exhibit 3: Overall ITS result plots with control and counterfactual line

# Data frames used for the figure:
# prop.mean    prop.mean.syn     model0     model.syn
# upper lower upper.syn lower.syn


svg("Exhibit 3_Overall three group plot with counterfactual_1Apr2024.svg",
    width=15, height=8, pointsize=18.5)
plot(prop.mean[prop.mean$group==1,]$time.rev,prop.mean[prop.mean$group==1,]$prop7*10,
     ylim=c(0,52),
     cex.axis=0.9,
     las=2,
     ylab="Medications co-dispensed per 1,000 opioid prescriptions",
     xlab="Pre-mandate period (month)                                         Post-mandate period (month)",
     pch=20,
     col="black",
     xaxt="n",
     frame.plot=FALSE)

# Add x-axis year labels
axis(1, at=c(1:12,14:25), labels=c(12:1,1:12), cex.axis=0.9)
# Label the policy change
segments(13,0,13,45, lty=2,lwd=2)

# Add in the points for the control
points(prop.mean[prop.mean$group==0,]$time.rev,
       prop.mean[prop.mean$group==0,]$prop7*10,
       col="darkgoldenrod3",pch=20)

points(prop.mean.syn[prop.mean.syn$group==0,]$time.rev,
       prop.mean.syn[prop.mean.syn$group==0,]$prop7*10,
       col="darkcyan", pch=20)

# Plot the first line segment for the intervention group
lines(prop.mean[prop.mean$group==1,]$time.rev[1:10],
      prop.mean[prop.mean$group==1,]$prop7[1:10]*10,col="black", lwd=3)
lines(prop.mean[prop.mean$group==1,]$time.rev[11:20],
      prop.mean[prop.mean$group==1,]$prop7[11:20]*10,col="black", lwd=3)


# Plot the first line segment for the control group
lines(prop.mean[prop.mean$group==0,]$time.rev[1:10], 
      prop.mean[prop.mean$group==0,]$prop7[1:10]*10, col="darkgoldenrod3",lwd=3)
lines(prop.mean.syn[prop.mean.syn$group==0,]$time.rev[1:10], 
      prop.mean.syn[prop.mean.syn$group==0,]$prop7[1:10]*10, col="darkcyan",lwd=3)

# Add the second line segment for the control
lines(prop.mean[prop.mean$group==0,]$time.rev[11:20], 
      prop.mean[prop.mean$group==0,]$prop7[11:20]*10, col="darkgoldenrod3",lwd=3)
lines(prop.mean.syn[prop.mean.syn$group==0,]$time.rev[11:20], 
      prop.mean.syn[prop.mean.syn$group==0,]$prop7[11:20]*10, col="darkcyan",lwd=3)



# Add the counterfactual for the intervention group
segments(16, model0$coef[1] + model0$coef[2]*16 + model0$coef[3]+model0$coef[4] + 
           model0$coef[5] + model0$coef[6]*16,
         25, model0$coef[1] + model0$coef[2]*25 + model0$coef[3]+model0$coef[4] + 
           model0$coef[5]*10 + model0$coef[6]*25,
         lty=2,col='grey20',lwd=3)

segments(16, model.syn$coef[1] + model.syn$coef[2]*16 + model.syn$coef[3]+model.syn$coef[4] + 
           model.syn$coef[5] + model.syn$coef[6]*16,
         25, model.syn$coef[1] + model.syn$coef[2]*25 + model.syn$coef[3]+model.syn$coef[4] + 
           model.syn$coef[5]*10 + model.syn$coef[6]*25,
         lty=3,col='grey20',lwd=3)

polygon(x = c(16:25, 25:16),
        y = c(upper, rev(lower)),
        col =  adjustcolor("grey20", alpha.f = 0.10), border = NA)
polygon(x = c(16:25, 25:16),
        y = c(upper.syn, rev(lower.syn)),
        col =  adjustcolor("grey20", alpha.f = 0.10), border = NA)

# Add in a legend
text(x=13, y=51, "Mandate time")
text(x=13, y=48,"in 10 states")
text(x=8, y=33, "Anxiolytic drugs ", col="darkgoldenrod3", adj=c(0,0))
text(x=8, y=15, "Naloxone", col="black", adj=c(0,0))
text(x=8, y=2.5, "Naloxone in synthetic", col="darkcyan", adj=c(0,0))
text(x=8, y=0, "control state", col="darkcyan", adj=c(0,0))
 

legend(x = 0.5, y=54,          # Position
       legend = c("Observed", 
                  "Counterfactual using anxiolytic drugs",
                  "Counterfactual using synthetic control"),  # Legend texts
       lty = c(1,2,3),           # Line types
       col = "black",           # Line colors
       lwd = 4,
       box.col = "white") 

dev.off() 

