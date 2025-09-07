library(readxl) 
library(data.table)
library(lubridate) 
library(tidyverse)
library(survival)
library(AdhereR)
library(ggpubr)
library(parallel)
library(arsenal)


### STEP1: FIND NALOXONE PRODUCT ID

list_mkted_prod_name = c("EVZIO","KLOXXADO","LIFEMS NALOXONE","NALOXONE HCL",
                         "NALOXONE HYDROCHLORIDE","NARCAN","NALOXONE")

# Product
d_product = fread("Product.gz")

# Get the product IDs from the product data where the MKTED_PROD_NM matches
naloxone_productID_NM = d_product[MKTED_PROD_NM %in% list_mkted_prod_name,c("PRODUCT_ID", "MKTED_PROD_NM","USC_CD", "USC_DESC", "STRNT_DESC")]

table(naloxone_productID_NM$MKTED_PROD_NM)
table(naloxone_productID_NM$USC_DESC)

# Remove USC_DESC as CRUDE/BULK MEDICINAL
naloxone_productID_NM = naloxone_productID_NM[USC_DESC=="OPIOID REV AGTS",]

list_naloxone_PRODUCT_ID = naloxone_productID_NM$PRODUCT_ID
# 70 unique product_id



### STEP2: FILTER RX DATA WITH PRODUCT ID

# Selectively read in Rx data

filenum_rx = c(seq(2014,2021,1))
datanames_rx = paste("FACT_RX_", filenum_rx, sep='')

for(i in 1:length(datanames_rx))
{
  assign (
    datanames_rx[i], 
    fread(file = paste("IQVIA\\Rx_data\\", datanames_rx[i], sep=""),
          select = c("SVC_DT", "PATIENT_ID","PRODUCT_ID","DAYS_SUPPLY_CNT","DSPNSD_QTY","PAY_TYP_DESC"), quote="")
    [PRODUCT_ID %in% list_naloxone_PRODUCT_ID]
  )
  gc()
} 


FACT_RX = rbind (FACT_RX_2014, FACT_RX_2015, FACT_RX_2016, FACT_RX_2017,
                 FACT_RX_2018, FACT_RX_2019, FACT_RX_2020, FACT_RX_2021)

RX_product = merge(FACT_RX,naloxone_productID_NM, by="PRODUCT_ID",all.x=TRUE )

table(RX_product$USC_DESC)


fwrite(RX_product, "RX_naloxone_2014_2021.csv")





