library(readxl) 
library(data.table)
library(lubridate)
library(tidyverse)
library(survival)


# Lookup lists for ICD10 codes
SUDcode = fread("ICD for SUD.csv")
# 661 unique codes
listSUD = SUDcode$DIAG_CD

filenum_dx = c(seq(201401, 201412, 1), seq(201501, 201512, 1),
               seq(201601, 201612, 1), seq(201701, 201712, 1),
               seq(201801, 201812, 1), seq(201901, 201912, 1), 
               seq(202001, 202012, 1), seq(202101, 202109, 1))
datanames_dx = paste("FACT_DX_", filenum_dx, ".gz", sep="")
datanames = paste("FACT_DX_", filenum_dx, sep="")

for(i in 1:length(datanames_dx))
{
  assign (
    datanames[i], 
    fread(file = paste("IQVIA\\Dx_data\\", datanames_dx[i], sep=""),
          select = c("SVC_DT", "PATIENT_ID", "DIAG_CD"))
    [DIAG_CD %in% listSUD]
  )
gc()
} 

# Had a warning message
# Warning message:
# Found and resolved improper quoting out-of-sample. First healed line 2665746: <<201603|20160331|36623155001|006|27902508384122732414|74|3|I|UNASSIGNED|40596|THIRD PARTY|I10|2|||||||"1366801139|0.30|14.0>>. 
# If the fields are not quoted (e.g. field separator does not appear within any field), try quote="" to avoid this warning.

# the case is not SUD related


# Combine all the DX data
df_list = mget(ls(pattern = "FACT_DX_.*"))

FACT_DX_2014_2021 = dplyr::bind_rows(df_list)
# 241,755,787  cases

# Save the data
fwrite (FACT_DX_2014_2021,"Cases_SUD_2014_2021.csv")

