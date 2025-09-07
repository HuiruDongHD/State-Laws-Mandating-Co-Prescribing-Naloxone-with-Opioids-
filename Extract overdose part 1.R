library(readxl) 
library(data.table)
library(lubridate)
library(tidyverse)
library(survival)


# Lookup lists for ICD10 codes
od = data.table(read_excel("ICD for non-fatal OD.xlsx"))


# Diagnosis data
d_diagnosis = fread("Diagnosis.gz")


# What ICD codes are showed up in the data
IQVIAlist = d_diagnosis %>% filter(grepl(paste0(od$DIAG_CD, collapse = "|"), DIAG_CD))
setorder (IQVIAlist, DIAG_CD)
# All showed up, that's good


filenum_dx = c(seq(201801, 201812, 1), seq(201901, 201912, 1), 
               seq(202001, 202012, 1), seq(202101, 202109, 1))
datanames_dx = paste("FACT_DX_", filenum_dx, ".gz", sep="")
datanames = paste("FACT_DX_", filenum_dx, sep="")

for(i in 1:length(datanames_dx))
{
  assign (
    datanames[i], 
    fread(file = paste("IQVIA\\Dx_data\\", datanames_dx[i], sep=""),
          select = c("SVC_DT", "PATIENT_ID", "DIAG_CD"))
    [DIAG_CD %in% IQVIAlist$DIAG_CD]
  )
} 



# Combine all the DX data
df_list = mget(ls(pattern = "FACT_DX_.*"))

FACT_DX_2018_2021 = dplyr::bind_rows(df_list)
# 289,333 cases

fwrite (FACT_DX_2018_2021,"Cases_OD_2022May26.csv")



