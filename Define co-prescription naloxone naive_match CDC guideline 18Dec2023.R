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


# dat_folder = ""


### Read in opioid Rx data and basic data cleaning

RX.opioid = fread(paste(dat_folder,"1_data\\Opioids\\RX_Patient_MME_2014to2021.csv",sep=''))
# 337,273,622 obs

RX.opioid.extra = fread(paste(dat_folder,"1_data\\Opioids\\RX_opioids_zip.chnl.pay_2014_2021.csv",sep=''))
# 351,517,666 obs without sample restrictions

# Step 0: keep Rxs after 2016 April 
# Convert service to date
RX.opioid$SVC_DT_date = ymd(RX.opioid$SVC_DT)

# Check how many are after March 2016
RX.opioid0 = RX.opioid[SVC_DT_date>="2016-04-01",]
nrow(RX.opioid0)
# 217,873,419


# Step 1
# Exclude obs with extreme values in DSPNSD_QTY and DAYS_SUPPLY_CNT
RX.res = RX.opioid0[DSPNSD_QTY>0 & DSPNSD_QTY<=270 &
                     DAYS_SUPPLY_CNT>0 & DAYS_SUPPLY_CNT<=50,]
#nrow(RX.res)/nrow(RX.opioid0)*100
# 215,999,026 obs (99.1% of full sample)

#summary(RX.res$DSPNSD_QTY)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.10   20.00   60.00   62.38   90.00  270.00 

#summary(RX.res$DAYS_SUPPLY_CNT)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 1.00    5.00   20.00   17.78   30.00   50.00 

# Calculate DMME
RX.res$DMME = (RX.res$DSPNSD_QTY/RX.res$DAYS_SUPPLY_CNT)* RX.res$Strength_Per_Unit * RX.res$MME_Conversion_Factor


sample0 = merge(RX.res, RX.opioid.extra, by=c("PATIENT_ID","SVC_DT","PRODUCT_ID"),all.x=TRUE)

# Save the sample
fwrite (sample0,paste(dat_folder,"1_data\\Opioids\\RX all patients after March 2016.csv",sep=''))
# 216,974,508 obs
nrow(sample0)

# Step 2
sample0 = fread(paste(dat_folder,"1_data\\Opioids\\RX all patients after March 2016.csv",sep=''))
# Restrict the sample to 10 states that had co-prescription mandate

# Fix the zip codes
sample0$nchar.zip = nchar(sample0$PAT_ZIP3)
table(sample0$nchar.zip)
# table(sample0[nchar.zip %in% c(1,2),]$PAT_ZIP3)
# table(sample0[nchar.zip==3,]$PAT_ZIP3)

# Add leading 0s
sample0$PAT_ZIP3.rev = sample0$PAT_ZIP3
sample0[nchar.zip %in% c(1,2),]$PAT_ZIP3.rev = str_pad(sample0[nchar.zip %in% c(1,2),]$PAT_ZIP3, 3, pad = "0")
sample0$nchar.zip.rev = nchar(sample0$PAT_ZIP3.rev)

# Double check
table(sample0$nchar.zip, sample0$nchar.zip.rev)
nrow(sample0[nchar.zip.rev==0,])/nrow(sample0)*100
# 4,745,844
# 2.2% missing

# Read in zip code with state info
zipstateall = fread(paste(dat_folder,"1_data\\Other\\Zip3 State.txt",sep=''))

# Add leading 0s
zipstateall$PAT_ZIP3.rev = str_pad(zipstateall$ZIP3, 3, pad = "0")
zipstateall=zipstateall[,c("state","PAT_ZIP3.rev")]

# Combine the state info to prescription data
Rxarea = merge(sample0, zipstateall, by="PAT_ZIP3.rev", all.x=TRUE)
# 216,974,508 obs

table(Rxarea$state,useNA="ifany")

Rxarea.restrict = Rxarea[state %in% c("AZ","CA","FL","NM","OH","RI","VA","VT","WA","NJ"),]
table(Rxarea.restrict$state)
# AZ       CA       FL             NJ       NM       OH       RI       VA       VT       WA 
# 4679420 17833401 14273078   4126048  1315155  8433287   588698  4904082   320643  5031082 

# Save the sample
fwrite (Rxarea.restrict,paste(dat_folder,"1_data\\Opioids\\RX_10 States_Sep2023.csv",sep=''))
#  61,504,894 obs

################################################################################
################################################################################

### Read in RX data for the states with mandates
RX10 = fread(paste(dat_folder,"1_data\\Opioids\\RX_10 States_Sep2023.csv",sep=''), select=c("PATIENT_ID", "SVC_DT_date","PRODUCT_ID","DAYS_SUPPLY_CNT","DMME","state"))
#  61,504,894 obs

sample = RX10[!duplicated(RX10),]
nrow(sample)
# 61,269,987 obs
# remove 234,907 (0.4% repeated obs)

# Opioid end date
sample$supply_end_date = sample$SVC_DT_date+sample$DAYS_SUPPLY_CNT

list_pat_sample = unique(sample$PATIENT_ID)
# 10,991,373 unique patients

##############################
# Find high dose prescriptions
dat.high = sample[DMME>=50,]
dat.high$flag.high=1
# 15,139,324 prescriptions with DMME>=50

fwrite(dat.high,paste(dat_folder,"1_data\\Opioids\\dat.high.10states.Sep2023.csv",sep=''))
rm(dat.high)
gc()


##############################
# Find benzo prescriptions
benzo.sample = fread(paste(dat_folder,"1_data\\Benzo and MOUD\\RX_benzo_2014_2021.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]
benzo.sample$SVC_DT_benzo = ymd(benzo.sample$SVC_DT)
benzo.sample$benzo_days = benzo.sample$DAYS_SUPPLY_CNT
benzo.sample = benzo.sample[,c("PATIENT_ID","benzo_days","SVC_DT_benzo")]
benzo.sample = benzo.sample[!duplicated(benzo.sample)]

# Define concurrent use of benzo
dat.benzo0 = merge(sample,benzo.sample, by="PATIENT_ID",allow.cartesian=TRUE)

# Remove all attached records that is after opioid end date
dat.benzo1 = dat.benzo0[SVC_DT_benzo<=supply_end_date,]

# Benzo end date
dat.benzo1$benzo_end_date = dat.benzo1$SVC_DT_benzo + dat.benzo1$benzo_days

# Keep all attached records that benzo end date overlaps opioid start date
dat.benzo2 = dat.benzo1[benzo_end_date>=SVC_DT_date,]

dat.benzo = dat.benzo2[,c("PATIENT_ID", "SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME","supply_end_date")]
dat.benzo = dat.benzo[!duplicated(dat.benzo)]
dat.benzo$flag.benzo=1
# 11,916,886 RXs that having benzo cocurrent use

fwrite(dat.benzo,paste(dat_folder,"1_data\\Benzo and MOUD\\dat.benzo.10states.Sep2023.csv",sep=""))
rm(benzo.sample,dat.benzo0,dat.benzo1,dat.benzo2,dat.benzo)
gc()


##############################
# Find data with OD history
OD.sample = fread(paste(dat_folder,"1_data\\Overdose and SUD\\Cases_OD_2014_2021_2022Jun22.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]
OD.sample$OD_date = ymd(OD.sample$SVC_DT)
OD.sample = OD.sample[,c("PATIENT_ID","OD_date")]

# Find RXs for patients who had OD history 
RX.OD = merge(sample, OD.sample, by="PATIENT_ID",allow.cartesian=TRUE)

# Keep only the OD records that before the RXs
RX.OD.res = RX.OD[OD_date<=SVC_DT_date,]

dat.OD = RX.OD.res[,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME","supply_end_date")]
dat.OD = dat.OD[!duplicated(dat.OD)]

dat.OD$flag.OD=1
# 254,333 records

fwrite(dat.OD,paste(dat_folder,"1_data\\Overdose and SUD\\dat.OD.10states.Sep2023.csv",sep=''))
rm(OD.sample, RX.OD, RX.OD.res, dat.OD)
gc()


##############################
# Find data with SUD history
# To match CDC guideline, use all SUD data
SUD.sample = fread(paste(dat_folder,"1_data\\Overdose and SUD\\Cases_SUD_2014_2021.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]

SUD.sample$SUD_date = ymd(SUD.sample$SVC_DT)
SUD.sample = SUD.sample[,c("PATIENT_ID","SUD_date")]

# Find RXs for patients who had OUD history 
setorder(sample,PATIENT_ID,SVC_DT_date)
setorder(SUD.sample, PATIENT_ID, SUD_date)
RX.SUD = merge(sample, SUD.sample, by="PATIENT_ID",allow.cartesian=TRUE)

# Keep only the SUD records that before the RXs
RX.SUD.res = RX.SUD[SUD_date<=SVC_DT_date,]

dat.SUD = RX.SUD.res[,c("PATIENT_ID","SVC_DT_date","PRODUCT_ID","DAYS_SUPPLY_CNT","DMME","state","supply_end_date")]
dat.SUD = dat.SUD[!duplicated(dat.SUD)]
dat.SUD$flag.SUD=1
# 14,115,766 obs

fwrite(dat.SUD, paste(dat_folder,"1_data\\Overdose and SUD\\dat.SUD.10states.Dec2023.csv",sep=''))
rm(SUD.sample,RX.SUD,RX.SUD.res,dat.SUD)
gc()


# Second, from MOUD RX data
MOUD.sample = fread(paste(dat_folder,"1_data\\Benzo and MOUD\\RX_MOUD_2014_2021.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]
MOUD.sample$MOUD_date = ymd(MOUD.sample$SVC_DT)
MOUD.sample = MOUD.sample[,c("PATIENT_ID","MOUD_date")]

# Find RXs for patients who ever took MOUD
RX.MOUD = merge(sample, MOUD.sample, by="PATIENT_ID", allow.cartesian=TRUE)

# Keep only the MOUD records that before the RXs
RX.MOUD.res = RX.MOUD[MOUD_date<=SVC_DT_date,]

dat.MOUD = RX.MOUD.res[,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME","supply_end_date")]
dat.MOUD = dat.MOUD[!duplicated(dat.MOUD)]

dat.MOUD$flag.MOUD=1
# 1,004,833 records

fwrite(dat.MOUD,paste(dat_folder,"1_data\\Benzo and MOUD\\dat.MOUD.10states.Sep2023.csv",sep=''))
rm(MOUD.sample,RX.MOUD,RX.MOUD.res,dat.MOUD)


# Third, additional medications for AUD
MAUD.sample = fread(paste(dat_folder,"1_data\\Medication for AUD\\RX_additional medications for AUD_2014_2021.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]
MAUD.sample$MAUD_date = ymd(MAUD.sample$SVC_DT)
MAUD.sample = MAUD.sample[,c("PATIENT_ID","MAUD_date")]

# Find RXs for patients who ever took additional AUD medications
RX.MAUD = merge(sample, MAUD.sample, by="PATIENT_ID", allow.cartesian=TRUE)

# Keep only the MAUD records that before the RXs
RX.MAUD.res = RX.MAUD[MAUD_date<=SVC_DT_date,]

dat.MAUD = RX.MAUD.res[,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME","supply_end_date")]
dat.MAUD = dat.MAUD[!duplicated(dat.MAUD)]

dat.MAUD$flag.MAUD=1
# 158,366 records


fwrite(dat.MAUD,paste(dat_folder,"1_data\\Medication for AUD\\dat.MAUD.10states.Dec2023.csv",sep=''))
rm(MAUD.sample,RX.MAUD,RX.MAUD.res,dat.MAUD)


##############################



dat.high = fread(paste(dat_folder,"1_data\\Opioids\\dat.high.10states.Sep2023.csv",sep=''))
dat.benzo = fread(paste(dat_folder,"1_data\\Benzo and MOUD\\dat.benzo.10states.Sep2023.csv",sep=''))
dat.OD = fread(paste(dat_folder,"1_data\\Overdose and SUD\\dat.OD.10states.Sep2023.csv",sep=''))
dat.SUD = fread(paste(dat_folder,"1_data\\Overdose and SUD\\dat.SUD.10states.Dec2023.csv",sep=''))
dat.MOUD = fread(paste(dat_folder,"1_data\\Benzo and MOUD\\dat.MOUD.10states.Sep2023.csv",sep=''))
dat.MAUD = fread(paste(dat_folder,"1_data\\Medication for AUD\\dat.MAUD.10states.Dec2023.csv",sep=''))

# Merge all the relevant data
df_list = list(dat.high, dat.benzo, dat.OD, dat.SUD, dat.MOUD, dat.MAUD) 
datall = Reduce(function(x, y) merge(x, y, by=c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME","supply_end_date"),all=TRUE), df_list)
datall = datall[!duplicated(datall)]
nrow(datall)
# 30,747,229 obs 

# Double check
table(datall$flag.high) 
table(datall$flag.benzo) 
table(datall$flag.OD) 
table(datall$flag.SUD) 
table(datall$flag.MOUD) 
table(datall$flag.MAUD) 
table(datall$flag.MOUD,datall$flag.MAUD, useNA="always")

# Save the sample
fwrite (datall,paste(dat_folder,"1_data\\Opioids\\CDC target_all patients_10states_match CDC guideline 18Dec2023.csv",sep=''))
# 30,747,229 obs 

rm(sample,RX10,df_list,list_pat_sample)



################################################################################
################################################################################

# Read in the sample
datall=fread(paste(dat_folder,"1_data\\Opioids\\CDC target_all patients_10states_match CDC guideline 18Dec2023.csv",sep=''))
# 30,747,229 obs 

list_include_pat = unique(datall$PATIENT_ID)
# 4,495,918 unique patients 


### Define co-prescription for naloxone
### Read in naloxone data
RX.nal.sample = fread(paste(dat_folder,"1_data\\Naloxone\\RX_naloxone_2014_2021.csv",sep=''))[PATIENT_ID %in% list_include_pat,]
RX.nal.sample = RX.nal.sample[!duplicated(RX.nal.sample),]
# 326,037 obs

RX.nal.sample$SVC_DT_nal = ymd(RX.nal.sample$SVC_DT)
RX.nal.sample = RX.nal.sample[,c("PATIENT_ID","SVC_DT_nal")]

# Define co-prescription
dat.co = merge(datall,RX.nal.sample, by="PATIENT_ID")

dat.co$gap = difftime(dat.co$SVC_DT_nal,dat.co$SVC_DT_date, units="days")
dat.co = dat.co[gap>=-365 & SVC_DT_nal<=supply_end_date, ]
# 2,569,575 obs

dat.co$flag7 = ifelse(dat.co$gap>=-7,1,0)
dat.co$flag8.1yr = ifelse(dat.co$gap>=-365 & dat.co$gap<=-8,1,0)
table(dat.co$flag7,dat.co$flag8.1yr)

# Remove duplicated records
copres.flag7 = dat.co[flag7==1,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME",
                   "flag7","flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD","flag.MAUD")]
copres.flag7 = copres.flag7[!duplicated(copres.flag7)]
# 373326 obs

copres.flag1yr = dat.co[flag8.1yr==1,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME",
                         "flag8.1yr","flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD","flag.MAUD")]
copres.flag1yr = copres.flag1yr[!duplicated(copres.flag1yr)]
# 1923567 obs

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
# 28,823,662 obs 

length(unique(dat.res.naive$PATIENT_ID))
# 4488224 patients included in these 10 states

### Aggregate based on state and month
agg = aggregate(dat.res.naive$flag7, by = list(dat.res.naive$state,dat.res.naive$month), sum)
colnames(agg) = c("state","month","flag7")
sum(agg$flag7)
# 316134 

agg.total = aggregate(dat.res.naive$flag7, by = list(dat.res.naive$state,dat.res.naive$month), length)
colnames(agg.total) = c("state","month","total")
sum(agg.total$total)
# 28823662 obs

agg.flag = merge(agg.total,agg, by=c("state","month"))
setorder(agg.flag, state, month)

table(agg.flag$state)

agg.flag$time = rep(1:66,times=10)

# Calculate # of co-dispensing per 100 opioid RXs
agg.flag$prop7 = agg.flag$flag7/agg.flag$total*100


# Save the plotdata
fwrite (agg.flag,paste(dat_folder,"1_data\\Opioids\\Naloxone naive records_all patients_10states_match CDC guideline 18Dec2023.csv",sep=''))
################################################################################
################################################################################


list_patient = unique(dat.res.naive$PATIENT_ID)
# 4488224 patients included in these 10 states


###  Define control series - Anxiolytic

### Read in control drugs data
RX.control.sample = fread(paste(dat_folder,"1_data\\Control groups\\RX_controls_2014_2021.csv",sep=''))[PATIENT_ID %in% list_patient,]
RX.control.sample = RX.control.sample[!duplicated(RX.control.sample),]
# 97,716,982 obs

# Find drug category: Anxiolytic
listdrug = data.table(read_excel(paste(dat_folder,"1_data\\Control groups\\Drug list - Anxiolytic.xlsx",sep='')))
table(listdrug$Category)
list.drug = listdrug[Category=="Anxiolytic",]$MKTED_PROD_NM

# Product
d_product = fread("\\\\rfawin.partners.org\\mgh-itafisma\\IQVIA\\Product.gz")

# Get the product IDs from the product data where the MKTED_PROD_NM matches
list.productID = d_product[MKTED_PROD_NM %in% list.drug, ]$PRODUCT_ID

# Filter the control data for the selected drug category
RX.control.sample2 = RX.control.sample[PRODUCT_ID %in% list.productID,]
RX.control.sample2$SVC_DT_control = ymd(RX.control.sample2$SVC_DT)
RX.control.sample2 = RX.control.sample2[,c("PATIENT_ID","SVC_DT_control")]
# 6,333,523 obs

### Define co-prescription
control.co = merge(dat.res.naive,RX.control.sample2, by="PATIENT_ID",allow.cartesian=TRUE)

control.co$gap = difftime(control.co$SVC_DT_control,control.co$SVC_DT_date, units="days")
control.co = control.co[gap>=-7 & SVC_DT_control<=supply_end_date,]
control.co$flag7.control=1

control.flag7 = control.co[,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME","flag7.control",
                                        "flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD","flag.MAUD")]
control.flag7 = control.flag7[!duplicated(control.flag7),]
# 1,086,282 obs

# Combine all files
datcontrol = merge(dat.res.naive, control.flag7, by=c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME",
                                               "flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD","flag.MAUD"),all=TRUE)
# 28,823,662 obs

datcontrol$month = substr(datcontrol$SVC_DT_date,1,7)
datcontrol[is.na(flag7.control),]$flag7.control=0
table(datcontrol$flag7.control) 


# Aggregate based on state and month
agg.control = aggregate(datcontrol$flag7.control, by = list(datcontrol$state,datcontrol$month), sum)
colnames(agg.control) = c("state","month","flag7")
sum(agg.control$flag7) 

agg.control.total = aggregate(datcontrol$flag7.control,by=list(datcontrol$state,datcontrol$month), length)
colnames(agg.control.total) = c("state","month","total")
sum(agg.control.total$total) 

agg.control.flag = merge(agg.control.total,agg.control, by=c("state","month"))
setorder(agg.control.flag, state, month)

table(agg.control.flag$state)

agg.control.flag$time = rep(1:66,times=10)

# Calculate # of co-dispensing per 100 opioid RXs
agg.control.flag$prop7 = agg.control.flag$flag7/agg.control.flag$total*100
summary(agg.control.flag$prop7)

# Save the data
fwrite (agg.control.flag,paste(dat_folder, "1_data\\Control groups\\Anxiolytic_all patients_10states_match CDC guideline 18Dec2023.csv",sep=''))









