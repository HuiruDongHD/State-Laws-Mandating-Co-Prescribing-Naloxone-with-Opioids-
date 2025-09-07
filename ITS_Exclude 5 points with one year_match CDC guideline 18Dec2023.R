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

# dat_folder = ""
# output_folder = ""

nal = fread(paste(dat_folder,"Opioids\\Naloxone naive records_all patients_10states_match CDC guideline 18Dec2023.csv",sep=''))
sum(nal$total) #28823662

anxi = fread(paste(dat_folder,"Control groups\\Anxiolytic_all patients_10states_match CDC guideline 18Dec2023.csv",sep=''))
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



################################################################################

# A preliminary OLS regression
# The following function fit an ITS model for each state and test autocorrelation

state_lm = function(df) {
  its_model = lm(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, data = df)
  summary(its_model)
}
state_lm_result=by(dat.approach1.restrict10, dat.approach1.restrict10$state, state_lm)
sink(file = paste(output_folder, "ITS\\With control_10states_10points_match CDC guideline.txt",sep=''))
state_lm_result
sink(file = NULL)

lm_dwt = function(df) {
  its_model = lm(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, data = df)
  summary(its_model)
  dwt(its_model,max.lag=12,alternative="two.sided")
}
dwt_result=by(dat.approach1.restrict10, dat.approach1.restrict10$state, lm_dwt)
sink(file = paste(output_folder,"ITS\\With control_10states_10points_DWT_match CDC guideline.txt",sep=''))
dwt_result
sink(file = NULL)


################################################################################
# Build and evaluate model for each individual state 


##### AZ
AZ = dat.approach1.restrict10[dat.approach1.restrict10$state == "AZ",]

# initial fitting
AZ.model0 = lm(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, data = AZ)
summary(AZ.model0)
# test for autocorrelation
dwt(AZ.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(AZ.model0))
acf(residuals(AZ.model0),type='partial')

# add autocorrelation
AZ.model0 = gls(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = AZ,
                method="ML")

AZ.model.p1 = update(AZ.model0,correlation=corARMA(p=1, form=~time.rev|group))
AZ.model.p3 = update(AZ.model0,correlation=corARMA(p=3, form=~time.rev|group))

# Likelihood-ratio tests to check whether the parameters of the AR process for the errors are necessary and sufficient
anova(AZ.model0, AZ.model.p1)
anova(AZ.model0, AZ.model.p3)
anova(AZ.model.p1, AZ.model.p3)
summary(AZ.model.p1)
summary(AZ.model.p3)


# pick the final model for AZ as AZ.model.p3



##### CA
CA = dat.approach1.restrict10[dat.approach1.restrict10$state == "CA",]

# initial fitting
CA.model0 = lm(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, data = CA)
summary(CA.model0)
# test for autocorrelation
dwt(CA.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(CA.model0))
acf(residuals(CA.model0),type='partial')

# add autocorrelation
CA.model0 = gls(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = CA,
                method="ML")

CA.model.p6 = update(CA.model0,correlation=corARMA(p=6, form=~time.rev|group))
CA.model.p10 = update(CA.model0,correlation=corARMA(p=10, form=~time.rev|group))
# Likelihood-ratio tests to check whether the parameters of the AR process for the errors are necessary and sufficient
anova(CA.model0, CA.model.p6)
anova(CA.model0, CA.model.p10)
anova(CA.model.p6, CA.model.p10)
summary(CA.model.p6)
summary(CA.model.p10)

# pick the final model for CA as CA.model.p10



##### FL
FL = dat.approach1.restrict10[dat.approach1.restrict10$state == "FL",]

# initial fitting
FL.model0 = lm(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = FL)
summary(FL.model0)
# test for autocorrelation
dwt(FL.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(FL.model0))
acf(residuals(FL.model0),type='partial')

# add autocorrelation
FL.model0 = gls(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = FL,
                method="ML")

FL.model.p1 = update(FL.model0,correlation=corARMA(p=1, form=~time.rev|group))
FL.model.p3 = update(FL.model0,correlation=corARMA(p=3, form=~time.rev|group))
# Likelihood-ratio tests to check whether the parameters of the AR process for the errors are necessary and sufficient
anova(FL.model0, FL.model.p1)
anova(FL.model0, FL.model.p3)
anova(FL.model.p1, FL.model.p3)
summary(FL.model.p1)
summary(FL.model.p3)

# pick the final model for FL as FL.model.p3





##### NJ
NJ = dat.approach1.restrict10[dat.approach1.restrict10$state == "NJ",]

# initial fitting
NJ.model0 = lm(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = NJ)
summary(NJ.model0)
# test for autocorrelation
dwt(NJ.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(NJ.model0))
acf(residuals(NJ.model0),type='partial')

# add autocorrelation
NJ.model0 = gls(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = NJ,
                method="ML")

NJ.model.p1 = update(NJ.model0,correlation=corARMA(p=1, form=~time.rev|group))
NJ.model.p3 = update(NJ.model0,correlation=corARMA(p=3, form=~time.rev|group))
NJ.model.p4 = update(NJ.model0,correlation=corARMA(p=4, form=~time.rev|group))

# Likelihood-ratio tests to check whether the parameters of the AR process for the errors are necessary and sufficient
anova(NJ.model0, NJ.model.p1)
anova(NJ.model0, NJ.model.p3)
anova(NJ.model0, NJ.model.p4)
anova(NJ.model.p1, NJ.model.p3)
anova(NJ.model.p1, NJ.model.p4)
anova(NJ.model.p3, NJ.model.p4)
summary(NJ.model.p1)
summary(NJ.model.p3)



# pick the final model for NJ as NJ.model.p3


##### NM
NM = dat.approach1.restrict10[dat.approach1.restrict10$state == "NM",]

# initial fitting
NM.model0 = lm(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = NM)
summary(NM.model0)
# test for autocorrelation
dwt(NM.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(NM.model0))
acf(residuals(NM.model0),type='partial')

NM.model0 = gls(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = NM,
                method="ML")
NM.model.p1 = update(NM.model0,correlation=corARMA(p=1, form=~time.rev|group))
anova(NM.model0,NM.model.p1)
summary(NM.model0)

# pick the final model for NM as NM.model0




##### OH
OH = dat.approach1.restrict10[dat.approach1.restrict10$state == "OH",]

# initial fitting
OH.model0 = lm(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = OH)
summary(OH.model0)
# test for autocorrelation
dwt(OH.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(OH.model0))
acf(residuals(OH.model0),type='partial')

# add autocorrelation
OH.model0 = gls(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = OH,
                method="ML")

OH.model.p2 = update(OH.model0,correlation=corARMA(p=2, form=~time.rev|group))
OH.model.p5 = update(OH.model0,correlation=corARMA(p=5, form=~time.rev|group))
# Likelihood-ratio tests to check whether the parameters of the AR process for the errors are necessary and sufficient
anova(OH.model0, OH.model.p2)
anova(OH.model0, OH.model.p5)
anova(OH.model.p2, OH.model.p5)
summary(OH.model.p5)

# pick the final model for OH as OH.model.p5



##### RI
RI = dat.approach1.restrict10[dat.approach1.restrict10$state == "RI",]

# initial fitting
RI.model0 = lm(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = RI)
summary(RI.model0)
# test for autocorrelation
dwt(RI.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(RI.model0))
acf(residuals(RI.model0),type='partial')

# add autocorrelation
RI.model0 = gls(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = RI,
                method="ML")

RI.model.p1 = update(RI.model0,correlation=corARMA(p=1, form=~time.rev|group))
RI.model.p3 = update(RI.model0,correlation=corARMA(p=3, form=~time.rev|group))
RI.model.p4 = update(RI.model0,correlation=corARMA(p=4, form=~time.rev|group))
RI.model.p5 = update(RI.model0,correlation=corARMA(p=5, form=~time.rev|group))
# Likelihood-ratio tests to check whether the parameters of the AR process for the errors are necessary and sufficient
anova(RI.model0, RI.model.p1)
anova(RI.model0, RI.model.p3)
anova(RI.model0, RI.model.p4)
anova(RI.model0, RI.model.p5)
anova(RI.model.p3, RI.model.p4)
anova(RI.model.p4, RI.model.p5)

summary(RI.model.p4)

# pick the final model for RI as RI.model.p4




##### VA
VA = dat.approach1.restrict10[dat.approach1.restrict10$state == "VA",]

# initial fitting
VA.model0 = lm(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = VA)
summary(VA.model0)
# test for autocorrelation
dwt(VA.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(VA.model0))
acf(residuals(VA.model0),type='partial')

# add autocorrelation
VA.model0 = gls(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = VA,
                method="ML")

VA.model.p1 = update(VA.model0,correlation=corARMA(p=1, form=~time.rev|group))
VA.model.p5 = update(VA.model0,correlation=corARMA(p=5, form=~time.rev|group))

# Likelihood-ratio tests to check whether the parameters of the AR process for the errors are necessary and sufficient
anova(VA.model0, VA.model.p1)
anova(VA.model0, VA.model.p5)
anova(VA.model.p1, VA.model.p5)

summary(VA.model.p5)

# pick the final model for VA as VA.model.p5



##### VT
VT = dat.approach1.restrict10[dat.approach1.restrict10$state == "VT",]

# initial fitting
VT.model0 = lm(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = VT)
summary(VT.model0)
# test for autocorrelation
dwt(VT.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(VT.model0))
acf(residuals(VT.model0),type='partial')

# add autocorrelation
VT.model0 = gls(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = VT,
                method="ML")

VT.model.p1 = update(VT.model0,correlation=corARMA(p=1, form=~time.rev|group))
VT.model.p3 = update(VT.model0,correlation=corARMA(p=3, form=~time.rev|group))

# Likelihood-ratio tests to check whether the parameters of the AR process for the errors are necessary and sufficient
anova(VT.model0, VT.model.p1)
anova(VT.model0, VT.model.p3)
anova(VT.model.p1, VT.model.p3)

summary(VT.model.p3)

# pick the final model for VT as VT.model.p3


##### WA
WA = dat.approach1.restrict10[dat.approach1.restrict10$state == "WA",]

# initial fitting
WA.model0 = lm(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = WA)
summary(WA.model0)
# test for autocorrelation
dwt(WA.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(WA.model0))
acf(residuals(WA.model0),type='partial')

# add autocorrelation
WA.model0 = gls(prop7*10 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = WA,
                method="ML")

# pick the final model for WA as WA.model0




################################################################################
# Final model:
# pick the final model for AZ as AZ.model.p3
# pick the final model for CA as CA.model.p10
# pick the final model for FL as FL.model.p3
# pick the final model for NJ as NJ.model.p3
# pick the final model for NM as NM.model0
# pick the final model for OH as OH.model.p5
# pick the final model for RI as RI.model.p4
# pick the final model for VA as VA.model.p5
# pick the final model for VT as VT.model.p3
# pick the final model for WA as WA.model0

# save the simple output with final models
sink(file = paste(output_folder,"ITS\\With control_10states_10points_Final model_match CDC guideline 18Dec2023.txt",sep=''), append=TRUE)
summary(AZ.model.p3); confint(AZ.model.p3)
summary(CA.model.p10); confint(CA.model.p10)
summary(FL.model.p3); confint(FL.model.p3)
summary(NJ.model.p3); confint(NJ.model.p3)
summary(NM.model0); confint(NM.model0)
summary(OH.model.p5); confint(OH.model.p5)
summary(RI.model.p4); confint(RI.model.p4)
summary(VA.model.p5); confint(VA.model.p5)
summary(VT.model.p3); confint(VT.model.p3)
summary(WA.model0); confint(WA.model0)
sink(file = NULL)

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


sink(file = paste(output_folder,"ITS\\With control_10states_10points_Result table_match CDC guideline 18Dec2023.txt",sep=''), append=TRUE)
Result.table(mod = AZ.model.p3)
Result.table(mod = CA.model.p10)
Result.table(mod = FL.model.p3)
Result.table(mod = NJ.model.p3)
Result.table(mod = NM.model0)
Result.table(mod = OH.model.p5)
Result.table(mod = RI.model.p4)
Result.table(mod = VA.model.p5)
Result.table(mod = VT.model.p3)
Result.table(mod = WA.model0)
sink(file = NULL)
    