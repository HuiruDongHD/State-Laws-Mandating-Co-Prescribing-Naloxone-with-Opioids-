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
library(tableone)


# Read in the sample
datall=fread("CDC target_all patients_10states_match CDC guideline 18Dec2023.csv")
# 30,747,229 obs

table(datall$state)

list_include_pat = unique(datall$PATIENT_ID)
# 4,495,918 unique patients


### Define co-prescription for naloxone
### Read in naloxone data
RX.nal.sample = fread("RX_naloxone_2014_2021.csv")[PATIENT_ID %in% list_include_pat,]
RX.nal.sample = RX.nal.sample[!duplicated(RX.nal.sample),]

RX.nal.sample$SVC_DT_nal = ymd(RX.nal.sample$SVC_DT)
RX.nal.sample = RX.nal.sample[,c("PATIENT_ID","SVC_DT_nal")]

# Define co-prescription
dat.co = merge(datall,RX.nal.sample, by="PATIENT_ID")

dat.co$gap = difftime(dat.co$SVC_DT_nal,dat.co$SVC_DT_date, units="days")
dat.co = dat.co[gap>=-365 & SVC_DT_nal<=supply_end_date, ]
# 2,569,575

dat.co$flag7 = ifelse(dat.co$gap>=-7,1,0)
dat.co$flag8.1yr = ifelse(dat.co$gap>=-365 & dat.co$gap<=-8,1,0)

# Remove duplicated records
copres.flag7 = dat.co[flag7==1,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME",
                                 "flag7","flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD","flag.MAUD")]
copres.flag7 = copres.flag7[!duplicated(copres.flag7)]
# 373326

copres.flag1yr = dat.co[flag8.1yr==1,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME",
                                       "flag8.1yr","flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD","flag.MAUD")]
copres.flag1yr = copres.flag1yr[!duplicated(copres.flag1yr)]
# 1923567

# Could have overlapping 


# Combining all files 
df_list = list(datall, copres.flag7, copres.flag1yr) 
dat = Reduce(function(x, y) merge(x, y, by=c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME",
                                             "flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD","flag.MAUD"),all=TRUE), df_list)
# 30,747,229 obs

dat$month = substr(dat$SVC_DT_date,1,7)
dat[is.na(flag7),]$flag7=0
dat[is.na(flag8.1yr),]$flag8.1yr=0

table(dat$flag7,dat$flag8.1yr)
table(dat$flag8.1yr)
# 316134 real coprescriptions; 1923567 8-1yr; 57192 overlaps



# ONLY KEEP THE NALOXONE NAIVE PATIENTS/PRESCRIPTIONS 
dat.res.naive = dat[flag8.1yr==0,]
# 28823662 obs 
table(dat.res.naive$flag7)

final.sample = unique(dat.res.naive$PATIENT_ID)
# 4488224 patients included in these 10 states


# Keep one year before and one year after the state mandate
# Policy effective month
# AZ: 2018-04: 2017-04; 2019-04
# CA: 2019-01: 2018-01; 2020-01
# FL: 2018-07: 2017-07; 2019-07
# NJ: 2020-05: 2019-05; 2021-05
# NM: 2019-06: 2018-06; 2020-06
# OH: 2018-12: 2017-12; 2019-12
# RI: 2018-07: 2017-07; 2019-07
# VA: 2017-03: 2016-04; 2018-03
# VT: 2017-07: 2016-07; 2018-07
# WA: 2018-11: 2017-11; 2019-11

dat.oneyear = dat.res.naive[(state=="AZ" & SVC_DT_date>="2017-04-01" & SVC_DT_date<="2019-04-30") |
                            (state=="CA" & SVC_DT_date>="2018-01-01" & SVC_DT_date<="2020-01-31") |
                            (state=="FL" & SVC_DT_date>="2017-07-01" & SVC_DT_date<="2019-07-31") |
                            (state=="NJ" & SVC_DT_date>="2019-05-01" & SVC_DT_date<="2021-05-31") |
                            (state=="NM" & SVC_DT_date>="2018-06-01" & SVC_DT_date<="2020-06-30") |
                            (state=="OH" & SVC_DT_date>="2017-12-01" & SVC_DT_date<="2019-12-31") |
                            (state=="RI" & SVC_DT_date>="2017-07-01" & SVC_DT_date<="2019-07-31") |
                            (state=="VA" & SVC_DT_date>="2016-04-01" & SVC_DT_date<="2018-03-31") |
                            (state=="VT" & SVC_DT_date>="2016-07-01" & SVC_DT_date<="2018-07-31") |
                            (state=="WA" & SVC_DT_date>="2017-11-01" & SVC_DT_date<="2019-11-30"),]
# 10,750,101 obs


# double check with the dataset used for ITS analysis (dat.approach1.restrict10)

agg.total = aggregate(dat.oneyear$flag7, by = list(dat.oneyear$state,dat.oneyear$month), length)
colnames(agg.total) = c("state","month","total")
setorder(agg.total, state, month)

# matched

# merge in demographic information 
sample.ID = unique(dat.oneyear$PATIENT_ID)
# 2,242,457 unique patients

# read in patient data
d_patient = fread(file = "Patient.gz",
                  select = c("PATIENT_ID","PAT_BRTH_YR_NBR","PAT_BRTH_YR_GRP","PAT_GENDER_CD","PAT_ETHNICITY"))[PATIENT_ID %in% sample.ID,]
# 2,242,457

pat.char = merge(dat.oneyear, d_patient, by="PATIENT_ID", all.x=TRUE)
# 10,750,101 obs
summary(pat.char$PAT_BRTH_YR_NBR, useNA="always")

# rough age at the prescription dispensed date
pat.char$age = year(pat.char$SVC_DT_date) - pat.char$PAT_BRTH_YR_NBR
summary(pat.char$age)
# double check age<12
check=pat.char[age<12,]

# Re-categorize age groups
pat.char$age_cat = ifelse(pat.char$age<35, "<35",
                         ifelse(pat.char$age>=35 & pat.char$age<55,"35-54", "55-85"))
pat.char[is.na(pat.char$age_cat),]$age_cat="z.UNKNOWN"

table(pat.char$age_cat, useNA="always")

# extra information about payment type
RX.opioid.extra = fread("RX_opioids_zip.chnl.pay_2014_2021.csv",
                        select = c("PATIENT_ID","SVC_DT","PRODUCT_ID","PAY_TYP_DESC"))[PATIENT_ID %in% sample.ID,]
RX.opioid.extra = RX.opioid.extra[!duplicated(RX.opioid.extra)]
# Convert service to date
RX.opioid.extra$SVC_DT_date = ymd(RX.opioid.extra$SVC_DT)
RX.opioid.extra = RX.opioid.extra[SVC_DT_date>="2016-04-01",]

RX.opioid.extra = RX.opioid.extra[,c("PATIENT_ID","SVC_DT_date","PRODUCT_ID","PAY_TYP_DESC")]
setorder (RX.opioid.extra, PATIENT_ID, SVC_DT_date, PRODUCT_ID, PAY_TYP_DESC)

# Just keep the first record for description purpose
payment = RX.opioid.extra %>% group_by(PATIENT_ID, SVC_DT_date, PRODUCT_ID) %>%
  arrange(PATIENT_ID, SVC_DT_date, PRODUCT_ID) %>%
  filter(row_number()==1)

# merge in

allinfo = merge (pat.char, payment, by=c("PATIENT_ID","SVC_DT_date","PRODUCT_ID"), all.x=TRUE)

table(allinfo$PAY_TYP_DESC, useNA="always")

# Re-categorize payment
allinfo$payment = allinfo$PAY_TYP_DESC
allinfo[allinfo$PAY_TYP_DESC=="MEDICARE PART D",]$payment="MEDICARE"

table(allinfo$PAY_TYP_DESC, allinfo$payment)

# Re-categorize race
allinfo$race = allinfo$PAT_ETHNICITY
allinfo[allinfo$PAT_ETHNICITY %in% c("UNKNOWN","UNSPECIFIED"),]$race = "z.UNKNOWN"
table(allinfo$race, allinfo$PAT_ETHNICITY)

# Policy effective month
# AZ: 2018-04: 2017-04; 2019-04
# CA: 2019-01: 2018-01; 2020-01
# FL: 2018-07: 2017-07; 2019-07
# NJ: 2020-05: 2019-05; 2021-05
# NM: 2019-06: 2018-06; 2020-06
# OH: 2018-12: 2017-12; 2019-12
# RI: 2018-07: 2017-07; 2019-07
# VA: 2017-03: 2016-04; 2018-03
# VT: 2017-07: 2016-07; 2018-07
# WA: 2018-11: 2017-11; 2019-11

allinfo$segment=0
allinfo[(state=="AZ" & SVC_DT_date<"2018-04-01") |
        (state=="CA" & SVC_DT_date<"2019-01-01") |
        (state=="FL" & SVC_DT_date<"2018-07-01") |
        (state=="NJ" & SVC_DT_date<"2020-05-01") |
        (state=="NM" & SVC_DT_date<"2019-06-01") |
        (state=="OH" & SVC_DT_date<"2018-12-01") |
        (state=="RI" & SVC_DT_date<"2018-07-01") |
        (state=="VA" & SVC_DT_date<"2017-03-01") |
        (state=="VT" & SVC_DT_date<"2017-07-01") |
        (state=="WA" & SVC_DT_date<"2018-11-01"),]$segment = 1

allinfo[(state=="AZ" & SVC_DT_date>"2018-04-30") |
        (state=="CA" & SVC_DT_date>"2019-01-31") |
        (state=="FL" & SVC_DT_date>"2018-07-31") |
        (state=="NJ" & SVC_DT_date>"2020-05-31") |
        (state=="NM" & SVC_DT_date>"2019-06-30") |
        (state=="OH" & SVC_DT_date>"2018-12-31") |
        (state=="RI" & SVC_DT_date>"2018-07-31") |
        (state=="VA" & SVC_DT_date>"2017-03-31") |
        (state=="VT" & SVC_DT_date>"2017-07-31") |
        (state=="WA" & SVC_DT_date>"2018-11-30"),]$segment = 2

table(allinfo$segment)
# 436326 on the month of mandates

allinfo2 = allinfo[segment %in% c(1,2),]

nrow(allinfo2)
# 10313775

table(allinfo2$segment)
# 1       2 
# 5831116 4482659 

allinfo2[is.na(flag.high),]$flag.high=0
allinfo2[is.na(flag.benzo),]$flag.benzo=0
allinfo2[is.na(flag.OD),]$flag.OD=0
allinfo2[is.na(flag.SUD),]$flag.SUD=0
allinfo2[is.na(flag.MOUD),]$flag.MOUD=0
allinfo2[is.na(flag.MAUD),]$flag.MAUD=0

allinfo2$flag.SUDALL = ifelse((allinfo2$flag.SUD==1 | allinfo2$flag.MOUD==1 | allinfo2$flag.MAUD==1 ), 1, 0)
table(allinfo2$flag.SUDALL, useNA="always")
table(allinfo2$flag.SUDALL, allinfo2$flag.SUD, useNA="always")
table(allinfo2$flag.SUDALL, allinfo2$flag.MOUD, useNA="always")
table(allinfo2$flag.SUDALL, allinfo2$flag.MAUD, useNA="always")


# Create a variable list 
listVars = c("age_cat","PAT_GENDER_CD","race", "payment","flag.high","flag.benzo",
             "flag.OD","flag.SUDALL","state")

#Define categorical variables
catVars = c("segment","age_cat","PAT_GENDER_CD","race", "payment","flag.high","flag.benzo",
            "flag.OD","flag.SUDALL","state")

# Stratified by race and ethnicity
table1_str = CreateTableOne(listVars, allinfo2, catVars, strata = c("segment"))
table1_str

# Save the results
table1_str_out = print(table1_str, exact = "stage", quote = FALSE, noSpaces = TRUE, printToggle = FALSE)
write.csv(table1_str_out, file = "Exhibit 2_stratified_18Dec2023.csv")

#Total Population
table1 = CreateTableOne(vars = listVars, data = allinfo2, factorVars = catVars)
table1
# Save the results
table1_out = print(table1, exact = "stage", quote = FALSE, noSpaces = TRUE, printToggle = FALSE)
write.csv(table1_out, file = "Exhibit 2_total_18Dec2023.csv")








# Double check
table(allinfo2$age_cat, useNA="always")
table(allinfo2$PAT_ETHNICITY, useNA="always")
table(allinfo2$age_cat, allinfo2$segment, useNA="always")
table(allinfo2$PAT_GENDER_CD, allinfo2$segment, useNA="always")
table(allinfo2$PAT_ETHNICITY, allinfo2$segment, useNA="always")
table(allinfo2$payment, allinfo2$segment, useNA="always")

table(allinfo2$flag.high, allinfo2$segment, useNA="always")
table(allinfo2$flag.benzo, allinfo2$segment, useNA="always")
table(allinfo2$flag.OD, allinfo2$segment, useNA="always")
table(allinfo2$flag.SUDALL, allinfo2$segment, useNA="always")

table(allinfo2$state, allinfo2$segment, useNA="always")


freq = allinfo2 %>% count(flag.high, flag.benzo, flag.OD, flag.SUDALL)
freq$sum.c = freq$flag.high+freq$flag.benzo+freq$flag.OD+freq$flag.SUDALL
freq$prop = freq$n/nrow(allinfo2)*100
(nrow(allinfo2)-sum(freq[sum.c==1,]$n))/nrow(allinfo2)*100
# 7252298 (70.3%) only marked with one indicator 
# 3061477 (29.7%) more than one 