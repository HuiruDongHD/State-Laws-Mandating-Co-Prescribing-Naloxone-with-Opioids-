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


dat.approach1.restrict10 = dat.withcontrol
################################################################################

# A preliminary OLS regression
# The following function fit an ITS model for each state and test autocorrelation

state_lm = function(df) {
  its_model = lm(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, data = df)
  summary(its_model)
}
state_lm_result=by(dat.approach1.restrict10, dat.approach1.restrict10$state, state_lm)
sink(file = paste(output_folder, "ITS\\Synthetic control.txt",sep=''))
state_lm_result
sink(file = NULL)

lm_dwt = function(df) {
  its_model = lm(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, data = df)
  summary(its_model)
  dwt(its_model,max.lag=12,alternative="two.sided")
}
dwt_result=by(dat.approach1.restrict10, dat.approach1.restrict10$state, lm_dwt)
sink(file = paste(output_folder,"ITS\\Synthetic control DWT.txt",sep=''))
dwt_result
sink(file = NULL)





################################################################################
# Build and evaluate model for each individual state 


##### AZ
AZ = dat.approach1.restrict10[dat.approach1.restrict10$state == "AZ",]

# initial fitting
AZ.model0 = lm(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, data = AZ)
summary(AZ.model0)
# test for autocorrelation
dwt(AZ.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(AZ.model0))
acf(residuals(AZ.model0),type='partial')

# add autocorrelation
AZ.model0 = gls(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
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
CA.model0 = lm(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, data = CA)
summary(CA.model0)
# test for autocorrelation
dwt(CA.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(CA.model0))
acf(residuals(CA.model0),type='partial')

# add autocorrelation
CA.model0 = gls(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = CA,
                method="ML")

CA.model.p1 = update(CA.model0,correlation=corARMA(p=1, form=~time.rev|group))
CA.model.p11 = update(CA.model0,correlation=corARMA(p=11, form=~time.rev|group))
# Likelihood-ratio tests to check whether the parameters of the AR process for the errors are necessary and sufficient
anova(CA.model0, CA.model.p1)
anova(CA.model0, CA.model.p11)
anova(CA.model.p1, CA.model.p11)
summary(CA.model.p11)

# pick the final model for CA as CA.model.p11



##### FL
FL = dat.approach1.restrict10[dat.approach1.restrict10$state == "FL",]

# initial fitting
FL.model0 = lm(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = FL)
summary(FL.model0)
# test for autocorrelation
dwt(FL.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(FL.model0))
acf(residuals(FL.model0),type='partial')

# add autocorrelation
FL.model0 = gls(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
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
NJ.model0 = lm(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = NJ)
summary(NJ.model0)
# test for autocorrelation
dwt(NJ.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(NJ.model0))
acf(residuals(NJ.model0),type='partial')

# add autocorrelation
NJ.model0 = gls(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = NJ,
                method="ML")

NJ.model.p1 = update(NJ.model0,correlation=corARMA(p=1, form=~time.rev|group))

# Likelihood-ratio tests to check whether the parameters of the AR process for the errors are necessary and sufficient
anova(NJ.model0, NJ.model.p1)
summary(NJ.model.p1)

# pick the final model for NJ as NJ.model.p1


##### NM
NM = dat.approach1.restrict10[dat.approach1.restrict10$state == "NM",]

# initial fitting
NM.model0 = lm(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = NM)
summary(NM.model0)
# test for autocorrelation
dwt(NM.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(NM.model0))
acf(residuals(NM.model0),type='partial')

NM.model0 = gls(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = NM,
                method="ML")
NM.model.p1 = update(NM.model0,correlation=corARMA(p=1, form=~time.rev|group))
anova(NM.model0,NM.model.p1)
summary(NM.model0)

# pick the final model for NM as NM.model0




##### OH
OH = dat.approach1.restrict10[dat.approach1.restrict10$state == "OH",]

# initial fitting
OH.model0 = lm(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = OH)
summary(OH.model0)
# test for autocorrelation
dwt(OH.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(OH.model0))
acf(residuals(OH.model0),type='partial')

# add autocorrelation
OH.model0 = gls(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = OH,
                method="ML")

OH.model.p9 = update(OH.model0,correlation=corARMA(p=9, form=~time.rev|group))
# Likelihood-ratio tests to check whether the parameters of the AR process for the errors are necessary and sufficient
anova(OH.model0, OH.model.p9)
summary(OH.model.p9)

# pick the final model for OH as OH.model.p9



##### RI
RI = dat.approach1.restrict10[dat.approach1.restrict10$state == "RI",]

# initial fitting
RI.model0 = lm(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = RI)
summary(RI.model0)
# test for autocorrelation
dwt(RI.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(RI.model0))
acf(residuals(RI.model0),type='partial')

# add autocorrelation
RI.model0 = gls(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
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
anova(RI.model.p1, RI.model.p3)
anova(RI.model.p3, RI.model.p4)
anova(RI.model.p1, RI.model.p4)
anova(RI.model.p4, RI.model.p5)

summary(RI.model.p4)

# pick the final model for RI as RI.model.p4




##### VA
VA = dat.approach1.restrict10[dat.approach1.restrict10$state == "VA",]

# initial fitting
VA.model0 = lm(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = VA)
summary(VA.model0)
# test for autocorrelation
dwt(VA.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(VA.model0))
acf(residuals(VA.model0),type='partial')

# add autocorrelation
VA.model0 = gls(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = VA,
                method="ML")

VA.model.p1 = update(VA.model0,correlation=corARMA(p=1, form=~time.rev|group))
VA.model.p5 = update(VA.model0,correlation=corARMA(p=5, form=~time.rev|group))
VA.model.p6 = update(VA.model0,correlation=corARMA(p=6, form=~time.rev|group))

# Likelihood-ratio tests to check whether the parameters of the AR process for the errors are necessary and sufficient
anova(VA.model0, VA.model.p1)
anova(VA.model0, VA.model.p5)
anova(VA.model.p1, VA.model.p5)
anova(VA.model.p5, VA.model.p6)


summary(VA.model.p6)

# pick the final model for VA as VA.model.p6



##### VT
VT = dat.approach1.restrict10[dat.approach1.restrict10$state == "VT",]

# initial fitting
VT.model0 = lm(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = VT)
summary(VT.model0)
# test for autocorrelation
dwt(VT.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(VT.model0))
acf(residuals(VT.model0),type='partial')

# add autocorrelation
VT.model0 = gls(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = VT,
                method="ML")

VT.model.p1 = update(VT.model0,correlation=corARMA(p=1, form=~time.rev|group))
VT.model.p3 = update(VT.model0,correlation=corARMA(p=3, form=~time.rev|group))
VT.model.p4 = update(VT.model0,correlation=corARMA(p=4, form=~time.rev|group))


# Likelihood-ratio tests to check whether the parameters of the AR process for the errors are necessary and sufficient
anova(VT.model0, VT.model.p1)
anova(VT.model0, VT.model.p3)
anova(VT.model.p1, VT.model.p3)
anova(VT.model.p3, VT.model.p4)


summary(VT.model.p4)

# pick the final model for VT as VT.model.p4


##### WA
WA = dat.approach1.restrict10[dat.approach1.restrict10$state == "WA",]

# initial fitting
WA.model0 = lm(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
               data = WA)
summary(WA.model0)
# test for autocorrelation
dwt(WA.model0, max.lag=12, alternative="two.sided")
# plot ACF and PACF
par(mfrow=c(1,2))
acf(residuals(WA.model0))
acf(residuals(WA.model0),type='partial')

# add autocorrelation
WA.model0 = gls(prop7 ~ time.rev + group + group*time.rev + level + trend.rev + group*level + group*trend.rev, 
                data = WA,
                method="ML")
WA.model.p1 = update(WA.model0,correlation=corARMA(p=1, form=~time.rev|group))
anova(WA.model0, WA.model.p1)
summary(WA.model0)

# pick the final model for WA as WA.model0


















################################################################################
# Final model:
# pick the final model for AZ as AZ.model.p3
# pick the final model for CA as CA.model.p11
# pick the final model for FL as FL.model.p3
# pick the final model for NJ as NJ.model.p1
# pick the final model for NM as NM.model0
# pick the final model for OH as OH.model.p9
# pick the final model for RI as RI.model.p4
# pick the final model for VA as VA.model.p6
# pick the final model for VT as VT.model.p4
# pick the final model for WA as WA.model0

# save the simple output with final models
sink(file = paste(output_folder,"ITS\\Synthetic control model outputs.txt",sep=''), append=TRUE)
summary(AZ.model.p3); confint(AZ.model.p3)
summary(CA.model.p11); confint(CA.model.p11)
summary(FL.model.p3); confint(FL.model.p3)
summary(NJ.model.p1); confint(NJ.model.p1)
summary(NM.model0); confint(NM.model0)
summary(OH.model.p9); confint(OH.model.p9)
summary(RI.model.p4); confint(RI.model.p4)
summary(VA.model.p6); confint(VA.model.p6)
summary(VT.model.p4); confint(VT.model.p4)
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


sink(file = paste(output_folder,"ITS\\Synthetic control full reports.txt",sep=''), append=TRUE)
Result.table(mod = AZ.model.p3)
Result.table(mod = CA.model.p11)
Result.table(mod = FL.model.p3)
Result.table(mod = NJ.model.p1)
Result.table(mod = NM.model0)
Result.table(mod = OH.model.p9)
Result.table(mod = RI.model.p4)
Result.table(mod = VA.model.p6)
Result.table(mod = VT.model.p4)
Result.table(mod = WA.model0)
sink(file = NULL)

    