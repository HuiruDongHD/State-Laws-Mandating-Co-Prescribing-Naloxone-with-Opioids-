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

filenum_dx = c(seq(201401, 201412, 1), seq(201501, 201512, 1),
               seq(201601, 201612, 1), seq(201701, 201712, 1))

# 2018-2021 data has already been extracted before in May
# seq(201801, 201812, 1), seq(201901, 201912, 1), 
# seq(202001, 202012, 1), seq(202101, 202109, 1)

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

# Had a warning message
# Warning message:
# Found and resolved improper quoting out-of-sample. First healed line 2665746: <<201603|20160331|36623155001|006|27902508384122732414|74|3|I|UNASSIGNED|40596|THIRD PARTY|I10|2|||||||"1366801139|0.30|14.0>>. 
# If the fields are not quoted (e.g. field separator does not appear within any field), try quote="" to avoid this warning.

# the case is not OD related


# Combine all the DX data
df_list = mget(ls(pattern = "FACT_DX_.*"))

FACT_DX_2014_2017 = dplyr::bind_rows(df_list)
# 560,965 cases

# Save the overdose 2014-2017 data
fwrite (FACT_DX_2014_2017,"Cases_OD_2014_2017_2022Jun22.csv")


################################################################################

# Read 2018-2021 data, which has already been extracted in May
FACT_DX_2018_2021=fread("Cases_OD_2022May26.csv")
# 289,333 cases

combine = rbind(FACT_DX_2014_2017,FACT_DX_2018_2021)

# Save the full overdose 2014-2021 data
fwrite (combine,"Cases_OD_2014_2021_2022Jun22.csv")

