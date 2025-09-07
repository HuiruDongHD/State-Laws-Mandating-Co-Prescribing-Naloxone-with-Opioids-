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
#dat_folder <- ""
########################################


### Read in opioid RX data for the states without mandates, total of 41 states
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
########################################


#### Test with the 10 states data #####
#  Recreate the results for the 10 states with mandates #
RX10 = fread(paste(dat_folder,"Opioids\\RX_10 States_Sep2023.csv",sep=''),
               select=c("PATIENT_ID", "SVC_DT_date","PRODUCT_ID","DAYS_SUPPLY_CNT","DMME","state"))
sample = RX10[!duplicated(RX10),]
sample$supply_end_date = sample$SVC_DT_date+sample$DAYS_SUPPLY_CNT
list_pat_sample = unique(sample$PATIENT_ID)
rm(RX10); gc()
########################################


# Now generate the naloxone co-prescription rates by month and state

# Load the relevant datasets

state.list = unique(sample$state)

#Benzo RX data
benzo.sample = fread(paste(dat_folder,"Benzo and MOUD\\RX_benzo_2014_2021.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]

#OD history data
OD.sample = fread(paste(dat_folder,"Overdose and SUD\\Cases_OD_2014_2021_2022Jun22.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]

#SUD history and OUD code
SUD.sample = fread(paste(dat_folder,"Overdose and SUD\\Cases_SUD_2014_2021.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]
OUDcode = fread(paste(dat_folder,"Overdose and SUD\\ICD for OUD.csv",sep=''))
SUD.sample = SUD.sample[DIAG_CD %in% OUDcode$DIAG_CD,]

#MOUD RX data
MOUD.sample = fread(paste(dat_folder,"Benzo and MOUD\\RX_MOUD_2014_2021.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]

#Naloxone data
RX.nal.sample = fread(paste(dat_folder,"Naloxone\\RX_naloxone_2014_2021.csv",sep=''))[PATIENT_ID %in% list_pat_sample,]
RX.nal.sample = RX.nal.sample[!duplicated(RX.nal.sample),]



# Calculate naloxone co-prescription for each state 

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
  # Find data with SUD (OUD only here) history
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
  

  # Merge all the relevant data
  df_list = list(dat.high, dat.benzo, dat.OD, dat.SUD, dat.MOUD) 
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
                                 "DMME","flag7","flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD")]
  copres.flag7 = copres.flag7 %>% distinct()
  
  copres.flag1yr = dat.co[flag8.1yr==1,c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID",
                                     "DMME","flag8.1yr","flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD")]
  copres.flag1yr = copres.flag1yr %>% distinct()
  
  # Combining all files 
  df_list = list(datall, copres.flag7, copres.flag1yr) 
  dat = Reduce(function(x, y) merge(x, y, by=c("PATIENT_ID","SVC_DT_date","state","DAYS_SUPPLY_CNT","PRODUCT_ID","DMME",
                                               "flag.high","flag.benzo","flag.OD","flag.SUD","flag.MOUD"),all=TRUE), df_list)
  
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
         paste("All States\\Sensitivity anlaysis\\",
               state.list[i],"_21Mar2024.csv", sep=''))
  
  rm(dat.high, dat.benzo, dat.OD, dat.SUD, dat.MOUD,df_list,datall,
     RX.nal.state,dat.co,copres.flag7,copres.flag1yr,dat,
     dat.res.naive,agg,agg.total,agg.flag, sample.state); gc()
}























