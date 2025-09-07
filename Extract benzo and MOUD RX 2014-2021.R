library(readxl) 
library(data.table)
library(lubridate) 
library(tidyverse)
library(survival)
library(AdhereR)
library(ggpubr)
library(parallel)
library(arsenal)



### STEP1: FIND BENZO PRODUCT ID

# Lookup lists
listBenzo = data.table(read_excel("RxRiskIndicatorList.xlsx", sheet = "Benzo"))

list.Benzo = listBenzo$MKTED_PROD_NM


# Product
d_product = fread("Product.gz")

# Get the product IDs from the product data where the MKTED_PROD_NM matches
benzo_productID_NM = d_product[MKTED_PROD_NM %in% list.Benzo, c("PRODUCT_ID", "MKTED_PROD_NM","USC_CD", "USC_DESC")]

table(benzo_productID_NM$MKTED_PROD_NM)
table(benzo_productID_NM$USC_DESC)


list_benzo_PRODUCT_ID = benzo_productID_NM$PRODUCT_ID
# 1847 unique product_id



### STEP2: FILTER RX DATA WITH PRODUCT ID

# Selectively read in Rx data

filenum_rx = c(seq(2014,2021,1))
datanames_rx = paste("FACT_RX_", filenum_rx, sep='')

for(i in 1:length(datanames_rx))
{
  assign (
    datanames_rx[i], 
    fread(file = paste("IQVIA\\Rx_data\\", datanames_rx[i], sep=""),
          select = c("SVC_DT", "PATIENT_ID","PRODUCT_ID","DAYS_SUPPLY_CNT"), quote="")
    [PRODUCT_ID %in% list_benzo_PRODUCT_ID]
  )
  gc()
} 


FACT_RX_benzo = rbind (FACT_RX_2014, FACT_RX_2015, FACT_RX_2016, FACT_RX_2017,
                 FACT_RX_2018, FACT_RX_2019, FACT_RX_2020, FACT_RX_2021)

RX_product_benzo = merge(FACT_RX_benzo,benzo_productID_NM, by="PRODUCT_ID",all.x=TRUE )

table(RX_product_benzo$USC_DESC)


fwrite(RX_product_benzo, "RX_benzo_2014_2021.csv")








################################################################################
### STEP1: FIND MOUD PRODUCT ID

# Lookup lists
listMOUD = data.table(read_excel("C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P4] Naloxone policy evaluation\\1_data\\Benzo and MOUD\\RxRiskIndicatorList.xlsx", 
                                  sheet = "MOUD"))

list.MOUD = listMOUD$MKTED_PROD_NM


# Product
d_product = fread("\\\\rfawin.partners.org\\mgh-itafisma\\IQVIA\\Product.gz")

# Get the product IDs from the product data where the MKTED_PROD_NM matches
MOUD_productID_NM = d_product[MKTED_PROD_NM %in% list.MOUD, c("PRODUCT_ID", "MKTED_PROD_NM","USC_CD", "USC_DESC")]
# 334
table(MOUD_productID_NM$MKTED_PROD_NM)
table(MOUD_productID_NM$USC_DESC)

# Restrict to DRUG DEPENDENCE
MOUD_productID_NM_res = MOUD_productID_NM[USC_DESC=="DRUG DEPENDENCE",]
# Removed 6 drugs; 15 left, which matches with the lookuplist
table(MOUD_productID_NM_res$MKTED_PROD_NM)
table(MOUD_productID_NM_res$USC_DESC)

list_MOUD_PRODUCT_ID = MOUD_productID_NM_res$PRODUCT_ID
# 202 unique product_id



### STEP2: FILTER RX DATA WITH PRODUCT ID

# Selectively read in Rx data

filenum_rx = c(seq(2014,2021,1))
datanames_rx = paste("FACT_RX_", filenum_rx, sep='')

for(i in 1:length(datanames_rx))
{
  assign (
    datanames_rx[i], 
    fread(file = paste("\\\\rfawin.partners.org\\mgh-itafisma\\IQVIA\\Rx_data\\", datanames_rx[i], sep=""),
          select = c("SVC_DT", "PATIENT_ID","PRODUCT_ID","DAYS_SUPPLY_CNT"), quote="")
    [PRODUCT_ID %in% list_MOUD_PRODUCT_ID]
  )
  gc()
} 


FACT_RX_MOUD = rbind (FACT_RX_2014, FACT_RX_2015, FACT_RX_2016, FACT_RX_2017,
                       FACT_RX_2018, FACT_RX_2019, FACT_RX_2020, FACT_RX_2021)

RX_product_MOUD = merge(FACT_RX_MOUD,MOUD_productID_NM_res, by="PRODUCT_ID",all.x=TRUE )

table(RX_product_MOUD$USC_DESC)


fwrite(RX_product_MOUD, "C:\\Users\\hd820\\OneDrive - Mass General Brigham\\Data Repository\\IQVIA_analysis\\[P4] Naloxone policy evaluation\\1_data\\Benzo and MOUD\\RX_MOUD_2014_2021.csv")

