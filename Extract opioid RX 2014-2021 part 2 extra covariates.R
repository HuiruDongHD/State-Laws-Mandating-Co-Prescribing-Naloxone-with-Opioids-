library(readxl) 
library(data.table)
library(lubridate) 
library(tidyverse)
library(survival)
library(AdhereR)
library(ggpubr)
library(parallel)
library(arsenal)

### STEP1: FIND OPIOID PRODUCT ID

# Lookup lists
lookup_drug_class = data.table(read_excel("lookup_lists.xlsx", sheet = "opioids_pain"))

# Filter down to opioid prescription only from the lookup lists
list_opioid_mkted_prod_name = lookup_drug_class$MKTED_PROD_NM

# Product
d_product = fread("Product.gz")

# Get the product IDs from the product data where the MKTED_PROD_NM matches
opioid_productID_NM = d_product[MKTED_PROD_NM %in% list_opioid_mkted_prod_name,c("PRODUCT_ID", "MKTED_PROD_NM","USC_CD", "USC_DESC", "STRNT_DESC")]

list_opioid_PRODUCT_ID = opioid_productID_NM$PRODUCT_ID
# 6197 unique product_id



### STEP2: FILTER RX DATA WITH PRODUCT ID

# Selectively read in Rx data

filenum_rx = c(seq(2014,2021,1))
datanames_rx = paste("FACT_RX_", filenum_rx, sep='')

for(i in 1:length(datanames_rx))
{
  assign (
    datanames_rx[i], 
    fread(file = paste("IQVIA\\Rx_data\\", datanames_rx[i], sep=""),
          select = c("SVC_DT", "PATIENT_ID","PRODUCT_ID",
                     "PAT_ZIP3","CHNL_CD","PAY_TYP_DESC"), quote="")
    [PRODUCT_ID %in% list_opioid_PRODUCT_ID]
  )
  gc()
} 


FACT_RX = rbind (FACT_RX_2014, FACT_RX_2015, FACT_RX_2016, FACT_RX_2017,
                 FACT_RX_2018, FACT_RX_2019, FACT_RX_2020, FACT_RX_2021)



fwrite(FACT_RX, "RX_opioids_zip.chnl.pay_2014_2021.csv")
# 351,517,666 LRx