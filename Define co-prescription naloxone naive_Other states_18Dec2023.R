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


## Define shared settings
# dat_folder = ""


### Read in opioid Rx data and basic data cleaning

RX.opioid = fread("RX_Patient_MME_2014to2021.csv")
# 337,273,622 obs

RX.opioid.extra = fread("RX_opioids_zip.chnl.pay_2014_2021.csv")
# 351,517,666 obs without sample restrictions

# Step 0: keep Rxs after 2016 April 
# Convert service to date
RX.opioid$SVC_DT_date = ymd(RX.opioid$SVC_DT)

# Check how many are after March 2016
RX.opioid0 = RX.opioid[SVC_DT_date>="2016-04-01",]
nrow(RX.opioid0)
# 217,873,419

# Check distribution of DSPNSD_QTY
#RX.opioid0 %>% dplyr::reframe(quants = quantile(DSPNSD_QTY, probs = c(0.25,0.5, 0.75, 0.95, 0.99, 0.995,0.999,0.9999)))
#quants
#1     20
#2     60
#3     90
#4    150
#5    240
#6    270 (99.5%)
#7    500
#8    1420
#hist(RX.opioid0[DSPNSD_QTY<=1500,]$DSPNSD_QTY,main="Histogram of quantity dispensed",xlab="DSPNSD_QTY")
#hist(RX.opioid0[DSPNSD_QTY<=600,]$DSPNSD_QTY,main="Histogram of quantity dispensed", xlab="DSPNSD_QTY")

# Keep DSPNSD_QTY<=270 (99.5%)



# check distribution of DAYS_SUPPLY_CNT
#RX.opioid0[!is.na(DAYS_SUPPLY_CNT),] %>% dplyr::reframe(quants = quantile(DAYS_SUPPLY_CNT, probs = c(0.25,0.5, 0.75, 0.95, 0.99, 0.995,0.999)))
#1      5
#2     20
#3     30
#4     30
#5     30
#6     50 (99.5%)
#7     90
#hist(RX.opioid0[DAYS_SUPPLY_CNT>0 & DAYS_SUPPLY_CNT<100,]$DAYS_SUPPLY_CNT)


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
fwrite (sample0,"RX all patients after March 2016.csv")
# 216,974,508 obs
nrow(sample0)

# Step 2
sample0 = fread("RX all patients after March 2016.csv")

# Fix the zip codes
sample0$nchar.zip = nchar(sample0$PAT_ZIP3)
# table(sample0$nchar.zip)
# table(sample0[nchar.zip %in% c(1,2),]$PAT_ZIP3)
# table(sample0[nchar.zip==3,]$PAT_ZIP3)

# Add leading 0s
sample0$PAT_ZIP3.rev = sample0$PAT_ZIP3
sample0[nchar.zip %in% c(1,2),]$PAT_ZIP3.rev = str_pad(sample0[nchar.zip %in% c(1,2),]$PAT_ZIP3, 3, pad = "0")
#sample0$nchar.zip.rev = nchar(sample0$PAT_ZIP3.rev)

# Double check
# table(sample0$nchar.zip, sample0$nchar.zip.rev)
# nrow(sample0[nchar.zip.rev==0,])/nrow(sample0)*100
# 4,745,844
# 2.2% missing

# Read in zip code with state info
zipstateall = fread("Zip3 State.txt")

# Add leading 0s
zipstateall$PAT_ZIP3.rev = str_pad(zipstateall$ZIP3, 3, pad = "0")
zipstateall=zipstateall[,c("state","PAT_ZIP3.rev")]

# Combine the state info to prescription data
Rxarea = merge(sample0, zipstateall, by="PAT_ZIP3.rev", all.x=TRUE)
# 216,974,508 obs

table(Rxarea$state,useNA="ifany")

Rxarea.restrict = Rxarea[!is.na(state) & !(state %in% c("AZ","CA","FL","NM","OH","RI","VA","VT","WA","NJ",
                                                        "VI","PR","AE")),]
table(Rxarea.restrict$state)
# 149,983,247 obs


# Save the sample
fwrite (Rxarea.restrict,"RX_41 States_Sep2023.csv")





################################################################################
################################################################################

### Read in RX data for the states with mandates
RX41 = fread(paste(dat_folder,"Opioids\\RX_41 States_Sep2023.csv",sep=''),
             select=c("PATIENT_ID", "SVC_DT_date","PRODUCT_ID","DAYS_SUPPLY_CNT","DMME","state"))
# 149,983,247 obs

sample = RX41[!duplicated(RX41),]
nrow(sample)
# 149,184,430 obs

# Opioid end date
sample$supply_end_date = sample$SVC_DT_date+sample$DAYS_SUPPLY_CNT

list_pat_sample = unique(sample$PATIENT_ID)
# 24,817,568 unique patients

rm(RX41);gc()


##### Test with the 10 states data #####
# # Recreate the results for these 10 states and compare with the primary analysis #
# RX10 = fread(paste(dat_folder,"Opioids\\RX_10 States_Sep2023.csv",sep=''),
#               select=c("PATIENT_ID", "SVC_DT_date","PRODUCT_ID","DAYS_SUPPLY_CNT","DMME","state"))
# sample = RX10[!duplicated(RX10),]
# sample$supply_end_date = sample$SVC_DT_date+sample$DAYS_SUPPLY_CNT
# list_pat_sample = unique(sample$PATIENT_ID)
# rm(RX10); gc()
########################################


state.list = unique(sample$state)

#Benzo RX data
benzo.sample = fread(paste(dat_folder,"Benzo and MOUD\\RX_benzo_2014_2021.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]
#OD history data
OD.sample = fread(paste(dat_folder,"Overdose and SUD\\Cases_OD_2014_2021_2022Jun22.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]
#SUD history and OUD code
SUD.sample = fread(paste(dat_folder,"Overdose and SUD\\Cases_SUD_2014_2021.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]
#MOUD RX data
MOUD.sample = fread(paste(dat_folder,"Benzo and MOUD\\RX_MOUD_2014_2021.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]
#Additional medications for AUD data
MAUD.sample = fread(paste(dat_folder,"Medication for AUD\\RX_additional medications for AUD_2014_2021.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]
#Naloxone data
RX.nal.sample = fread(paste(dat_folder,"Naloxone\\RX_naloxone_2014_2021.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]
RX.nal.sample = RX.nal.sample[!duplicated(RX.nal.sample),]



######## Now calculate naloxone co-prescription for each state ###########

for (i in 1:length(state.list)){

  sample.state = sample[state==state.list[i],]
  
  ##############################
  # Find high dose prescriptions
  dat.high = sample.state %>%
    filter(DMME>=50) %>%
    mutate(flag.high=1)
  
  gc()
  
  ##############################
  # Find benzo prescriptions
  benzo.state = benzo.sample %>%
    filter(PATIENT_ID %in% sample.state$PATIENT_ID) %>%
    mutate(SVC_DT_benzo=ymd(SVC_DT),
            benzo_days=DAYS_SUPPLY_CNT) %>%
   distinct()
  benzo.state = benzo.state[,c("PATIENT_ID", "benzo_days", "SVC_DT_benzo")]
  
  # Define concurrent use of benzo
  dat.benzo0 = merge(sample.state,benzo.state, by="PATIENT_ID",allow.cartesian=TRUE)
  
  # Remove all attached records that is after opioid end date
  dat.benzo = dat.benzo0 %>% 
    mutate(benzo_end_date=SVC_DT_benzo+benzo_days) %>%
    filter(SVC_DT_benzo<=supply_end_date & benzo_end_date>=SVC_DT_date) %>%
    distinct() %>%
    mutate(flag.benzo=1)
  dat.benzo = dat.benzo[,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME","supply_end_date","flag.benzo")]
  
  rm(benzo.state, dat.benzo0); gc()
  
  
  ##############################
  # Find data with OD history
  OD.state = OD.sample %>%
    filter(PATIENT_ID %in% sample.state$PATIENT_ID) %>%
    mutate(OD_date=ymd(SVC_DT)) 
  OD.state = OD.state[,c("PATIENT_ID","OD_date")]

  # Find RXs for patients who had OD history 
  RX.OD = merge(sample.state, OD.state, by="PATIENT_ID",allow.cartesian=TRUE)
  
  # Keep only the OD records that before the RXs
  dat.OD = RX.OD %>%
    filter(OD_date<=SVC_DT_date) %>%
    distinct() %>%
    mutate(flag.OD=1)
  dat.OD = dat.OD[,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME","supply_end_date","flag.OD")]
  
  rm(OD.state, RX.OD); gc()


  ##############################
  # Find data with SUD history
  SUD.sample.selected = SUD.sample %>%
    filter(PATIENT_ID %in% sample.state$PATIENT_ID) %>%
    mutate(SUD_date=ymd(SVC_DT)) 
  SUD.sample.selected = SUD.sample.selected[,c("PATIENT_ID","SUD_date")]
 
  
  # Find RXs for patients who had SUD history 
  setorder(sample.state,PATIENT_ID,SVC_DT_date)
  setorder(SUD.sample.selected, PATIENT_ID, SUD_date)
  RX.SUD = merge(sample.state, SUD.sample.selected, by="PATIENT_ID",allow.cartesian=TRUE)
  
  # Keep only the SUD records that before the RXs
  dat.SUD = RX.SUD %>%
    filter(SUD_date<=SVC_DT_date) %>%
    distinct() %>%
    mutate(flag.SUD=1)
  dat.SUD = dat.SUD[,c("PATIENT_ID","SVC_DT_date","PRODUCT_ID","DAYS_SUPPLY_CNT","DMME","state","supply_end_date","flag.SUD")]

  rm(SUD.sample.selected, RX.SUD); gc()
  
  # Second, from MOUD RX data
  MOUD.state = MOUD.sample %>%
    filter((PATIENT_ID %in% sample.state$PATIENT_ID)) %>%
    mutate(MOUD_date=ymd(SVC_DT)) 
  MOUD.state = MOUD.state[,c("PATIENT_ID","MOUD_date")]
  
  # Find RXs for patients who ever took MOUD
  RX.MOUD = merge(sample.state, MOUD.state, by="PATIENT_ID", allow.cartesian=TRUE)
  
  # Keep only the MOUD records that before the RXs
  dat.MOUD = RX.MOUD %>%
    filter(MOUD_date<=SVC_DT_date) %>%
    distinct() %>%
    mutate(flag.MOUD=1)
  dat.MOUD = dat.MOUD[,c("PATIENT_ID","SVC_DT_date","PRODUCT_ID","DAYS_SUPPLY_CNT","DMME","state","supply_end_date","flag.MOUD")]
  
  rm(MOUD.state, RX.MOUD); gc()
  
  
  # Third, from additional MAUD RX data
  MAUD.state = MAUD.sample %>%
    filter((PATIENT_ID %in% sample.state$PATIENT_ID)) %>%
    mutate(MAUD_date=ymd(SVC_DT)) 
  MAUD.state = MAUD.state[,c("PATIENT_ID","MAUD_date")]
  
  # Find RXs for patients who ever took MAUD
  RX.MAUD = merge(sample.state, MAUD.state, by="PATIENT_ID", allow.cartesian=TRUE)
  
  # Keep only the MOUD records that before the RXs
  dat.MAUD = RX.MAUD %>%
    filter(MAUD_date<=SVC_DT_date) %>%
    distinct() %>%
    mutate(flag.MAUD=1)
  dat.MAUD = dat.MAUD[,c("PATIENT_ID","SVC_DT_date","PRODUCT_ID","DAYS_SUPPLY_CNT","DMME","state","supply_end_date","flag.MAUD")]
  
  rm(MAUD.state, RX.MAUD); gc()
  
  

  # Merge all the relevant data
  df_list = list(dat.high, dat.benzo, dat.OD, dat.SUD, dat.MOUD, dat.MAUD) 
  datall = Reduce(function(x, y) merge(x, y, by=c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME","supply_end_date"),all=TRUE, allow.cartesian=TRUE), df_list)
  datall = datall[!duplicated(datall)]
  
  ###########################################################################
  
  ### Define co-prescription for naloxone
  RX.nal.state = RX.nal.sample %>%
    filter(PATIENT_ID %in% datall$PATIENT_ID) %>%
    mutate(SVC_DT_nal=ymd(SVC_DT)) 
  RX.nal.state = RX.nal.state[,c("PATIENT_ID","SVC_DT_nal")]
  
  # Define co-prescription
  dat.co = merge(datall,RX.nal.state, by="PATIENT_ID")
  
  dat.co = dat.co %>%
    mutate(gap=difftime(SVC_DT_nal,SVC_DT_date,units="days")) %>%
    filter(gap>=-365 & SVC_DT_nal<=supply_end_date) %>%
    mutate(flag7=ifelse(gap>=-7,1,0),
           flag8.1yr=ifelse(gap>=-365 & gap<=-8, 1,0))
  
  # Remove duplicated records
  copres.flag7 = dat.co[flag7==1,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID",
                                 "DMME","flag7","flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD","flag.MAUD")]
  copres.flag7 = copres.flag7 %>% distinct()
  
  copres.flag1yr = dat.co[flag8.1yr==1,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID",
                                     "DMME","flag8.1yr","flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD","flag.MAUD")]
  copres.flag1yr = copres.flag1yr %>% distinct()
  
  # Combining all files 
  df_list = list(datall, copres.flag7, copres.flag1yr) 
  dat = Reduce(function(x, y) merge(x, y, by=c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME",
                                               "flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD","flag.MAUD"),all=TRUE), df_list)
  
  dat$month = substr(dat$SVC_DT_date,1,7)
  dat[is.na(flag7),]$flag7=0
  dat[is.na(flag8.1yr),]$flag8.1yr=0
  
  # ONLY KEEP THE NALOXONE NAIVE PATIENTS/PRESCRIPTIONS 
  dat.res.naive = dat[flag8.1yr==0,]

  ### Aggregate based on state and month
  agg = aggregate(dat.res.naive$flag7, by = list(dat.res.naive$state,dat.res.naive$month), sum)
  colnames(agg) = c("state","month","flag7")
  
  agg.total = aggregate(dat.res.naive$flag7, by = list(dat.res.naive$state,dat.res.naive$month), length)
  colnames(agg.total) = c("state","month","total")
  
  agg.flag = merge(agg.total,agg, by=c("state","month"))
  setorder(agg.flag, state, month)
  
  # Calculate # of co-dispensing per 100 opioid RXs
  agg.flag$prop7 = agg.flag$flag7/agg.flag$total*100
  
  # Save the data
  fwrite(agg.flag,
         paste("All States\\",state.list[i],"_18Dec2023.csv", sep=''))
  
  rm(dat.high, dat.benzo, dat.OD, dat.SUD, dat.MOUD,dat.MAUD,df_list,datall,
     RX.nal.state,dat.co,copres.flag7,copres.flag1yr,dat,
     dat.res.naive,agg,agg.total,agg.flag, sample.state); gc()
}























