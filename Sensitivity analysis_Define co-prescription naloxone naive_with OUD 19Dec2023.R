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


### Read in RX data for the states with mandates
RX10 = fread(paste(dat_folder,"Opioids\\RX_10 States_Sep2023.csv",sep=''), select=c("PATIENT_ID", "SVC_DT_date","PRODUCT_ID","DAYS_SUPPLY_CNT","DMME","state"))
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
# Find data with SUD history
# Sensitivity: Focus only on opioid use disorder
SUD.sample = fread(paste(dat_folder,"Overdose and SUD\\Cases_SUD_2014_2021.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]
OUDcode = fread(paste(dat_folder,"Overdose and SUD\\ICD for OUD.csv",sep=''))

OUD.sample = SUD.sample[DIAG_CD %in% OUDcode$DIAG_CD,]
OUD.sample$SUD_date = ymd(OUD.sample$SVC_DT)
OUD.sample = OUD.sample[,c("PATIENT_ID","SUD_date")]

# Find RXs for patients who had OUD history 
setorder(sample,PATIENT_ID,SVC_DT_date)
setorder(OUD.sample, PATIENT_ID, SUD_date)
RX.OUD = merge(sample, OUD.sample, by="PATIENT_ID",allow.cartesian=TRUE)

# Keep only the SUD records that before the RXs
RX.OUD.res = RX.OUD[SUD_date<=SVC_DT_date,]

dat.OUD = RX.OUD.res[,c("PATIENT_ID","SVC_DT_date","PRODUCT_ID","DAYS_SUPPLY_CNT","DMME","state","supply_end_date")]
dat.OUD = dat.OUD[!duplicated(dat.OUD)]
dat.OUD$flag.SUD=1
# 5,012,687 obs

fwrite(dat.OUD, paste(dat_folder,"Overdose and SUD\\dat.OUD.10states.Sep2023.csv",sep=''))
rm(OUD.sample,OUDcode,RX.OUD,RX.OUD.res,SUD.sample,dat.OUD)
gc()

##############################

dat.high = fread(paste(dat_folder,"Opioids\\dat.high.10states.Sep2023.csv",sep=''))
dat.benzo = fread(paste(dat_folder,"Benzo and MOUD\\dat.benzo.10states.Sep2023.csv",sep=''))
dat.OD = fread(paste(dat_folder,"Overdose and SUD\\dat.OD.10states.Sep2023.csv",sep=''))
dat.OUD = fread(paste(dat_folder,"Overdose and SUD\\dat.OUD.10states.Sep2023.csv",sep=''))
dat.MOUD = fread(paste(dat_folder,"Benzo and MOUD\\dat.MOUD.10states.Sep2023.csv",sep=''))


# Merge all the relevant data
df_list = list(dat.high, dat.benzo, dat.OD, dat.OUD, dat.MOUD) 
datall = Reduce(function(x, y) merge(x, y, by=c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME","supply_end_date"),all=TRUE), df_list)
datall = datall[!duplicated(datall)]
nrow(datall)
# 25,602,955 obs

# Double check
table(datall$flag.high) 
table(datall$flag.benzo) 
table(datall$flag.OD) 
table(datall$flag.SUD) 
table(datall$flag.MOUD) 

# Save the sample
fwrite (datall,paste(dat_folder,"Opioids\\CDC target_all patients_10states.Sep2023.csv",sep=''))
# 25,602,955 obs

rm(sample,df_list,list_pat_sample)



################################################################################
################################################################################

# Read in the sample
datall=fread(paste(dat_folder,"Opioids\\CDC target_all patients_10states.Sep2023.csv",sep=''))
# 25,602,955 obs

list_include_pat = unique(datall$PATIENT_ID)
# 3,946,344 unique patients


### Define co-prescription for naloxone
### Read in naloxone data
RX.nal.sample = fread(paste(dat_folder,"Naloxone\\RX_naloxone_2014_2021.csv",sep=''))[PATIENT_ID %in% list_include_pat,]
RX.nal.sample = RX.nal.sample[!duplicated(RX.nal.sample),]
# 312,827

RX.nal.sample$SVC_DT_nal = ymd(RX.nal.sample$SVC_DT)
RX.nal.sample = RX.nal.sample[,c("PATIENT_ID","SVC_DT_nal")]

# Define co-prescription
dat.co = merge(datall,RX.nal.sample, by="PATIENT_ID")

dat.co$gap = difftime(dat.co$SVC_DT_nal,dat.co$SVC_DT_date, units="days")
dat.co = dat.co[gap>=-365 & SVC_DT_nal<=supply_end_date, ]
# 2,318,421

dat.co$flag7 = ifelse(dat.co$gap>=-7,1,0)
dat.co$flag8.1yr = ifelse(dat.co$gap>=-365 & dat.co$gap<=-8,1,0)
table(dat.co$flag7,dat.co$flag8.1yr)

# Remove duplicated records
copres.flag7 = dat.co[flag7==1,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME",
                   "flag7","flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD")]
copres.flag7 = copres.flag7[!duplicated(copres.flag7)]
# 333924

copres.flag1yr = dat.co[flag8.1yr==1,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME",
                         "flag8.1yr","flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD")]
copres.flag1yr = copres.flag1yr[!duplicated(copres.flag1yr)]
# 1735600

# Could have overlapping 


# Combining all files 
df_list = list(datall, copres.flag7, copres.flag1yr) 
dat = Reduce(function(x, y) merge(x, y, by=c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME",
                                             "flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD"),all=TRUE), df_list)
# 25,602,955 obs

dat$month = substr(dat$SVC_DT_date,1,7)
dat[is.na(flag7),]$flag7=0
dat[is.na(flag8.1yr),]$flag8.1yr=0

table(dat$flag7,dat$flag8.1yr)
table(dat$flag8.1yr)
# 281921 real coprescriptions; 1735600 8-1yr; 52003 overlaps 



# ONLY KEEP THE NALOXONE NAIVE PATIENTS/PRESCRIPTIONS 
dat.res.naive = dat[flag8.1yr==0,]
# 23867355 obs


### Aggregate based on state and month
agg = aggregate(dat.res.naive$flag7, by = list(dat.res.naive$state,dat.res.naive$month), sum)
colnames(agg) = c("state","month","flag7")
sum(agg$flag7)
# 281921

agg.total = aggregate(dat.res.naive$flag7, by = list(dat.res.naive$state,dat.res.naive$month), length)
colnames(agg.total) = c("state","month","total")
sum(agg.total$total)
# 23867355 obs

agg.flag = merge(agg.total,agg, by=c("state","month"))
setorder(agg.flag, state, month)

table(agg.flag$state)

agg.flag$time = rep(1:66,times=10)

# Calculate # of co-dispensing per 100 opioid RXs
agg.flag$prop7 = agg.flag$flag7/agg.flag$total*100


# Save the plotdata
fwrite (agg.flag,paste(dat_folder,"Opioids\\Naloxone naive records_all patients_10states.Sep2023.csv",sep=''))
################################################################################
################################################################################


list_patient = unique(dat.res.naive$PATIENT_ID)
# 3937761 patients included in these 10 states


###  Define control series - Anxiolytic


### Read in control drugs data
RX.control.sample = fread(paste(dat_folder,"Control groups\\RX_controls_2014_2021.csv",sep=''))[PATIENT_ID %in% list_patient,]
RX.control.sample = RX.control.sample[!duplicated(RX.control.sample),]
# 87,778,911

# Find drug category: Anxiolytic
listdrug = data.table(read_excel(paste(dat_folder,"Control groups\\Drug list - Anxiolytic.xlsx",sep='')))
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
# 5,524,487

### Define co-prescription
control.co = merge(dat.res.naive,RX.control.sample2, by="PATIENT_ID",allow.cartesian=TRUE)

control.co$gap = difftime(control.co$SVC_DT_control,control.co$SVC_DT_date, units="days")
control.co = control.co[gap>=-7 & SVC_DT_control<=supply_end_date,]
control.co$flag7.control=1

control.flag7 = control.co[,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME","flag7.control",
                                        "flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD")]
control.flag7 = control.flag7[!duplicated(control.flag7),]
# 899,333

# Combine all files

datcontrol = merge(dat.res.naive, control.flag7, by=c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME",
                                               "flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD"),all=TRUE)
# 23,867,355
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
fwrite (agg.control.flag,paste(dat_folder,"Control groups\\Anxiolytic_all patients_10states.19Dec2023.csv",sep=''))









