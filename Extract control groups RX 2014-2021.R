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
listdrug = data.table(read_excel("Drug list.xlsx", sheet = "Drugs_to_extract"))

list.drug = listdrug$MKTED_PROD_NM


# Product
d_product = fread("Product.gz")

# Get the product IDs from the product data where the MKTED_PROD_NM matches
productID_NM = d_product[MKTED_PROD_NM %in% list.drug, c("PRODUCT_ID", "MKTED_PROD_NM", "USC_DESC")]

table(productID_NM$MKTED_PROD_NM)
table(productID_NM$USC_DESC)


list_PRODUCT_ID = productID_NM$PRODUCT_ID
# 9630 unique product_id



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
    [PRODUCT_ID %in% list_PRODUCT_ID]
  )
  gc()
} 


FACT_RX = rbind (FACT_RX_2014, FACT_RX_2015, FACT_RX_2016, FACT_RX_2017,
                       FACT_RX_2018, FACT_RX_2019, FACT_RX_2020, FACT_RX_2021)

setorder(FACT_RX, PATIENT_ID, SVC_DT)

fwrite(FACT_RX, "RX_controls_2014_2021.csv")

