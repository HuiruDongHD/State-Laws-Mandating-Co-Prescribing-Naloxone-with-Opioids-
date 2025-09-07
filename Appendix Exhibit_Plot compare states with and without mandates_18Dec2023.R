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
library(geofacet)
library(grid)

#dat_folder = ""

filenames = list.files(paste(dat_folder,"Opioids\\All States\\",sep=''), full.names = TRUE)
filenames = filenames[2:52]
# create data file names to store the state data
datanames <- paste("State",seq(1,length(filenames),1),sep="")

# load data for each state
for (i in 1:length(datanames))
{
  assign(datanames[i],fread(filenames[i]))
}

# combine all data
df_all = mget(ls(pattern = "State.*"))
datall = bind_rows(df_all)
setorder(datall,state,month)
datall$time = rep(1:66,times=51)

sum(datall$total)
# 98,759,786 obs
sum(datall$flag7)
# 741,378

# code level variable, level=1 with mandate; level=0 without mandate 
# Policy effective month
# AZ: 2018-04: time 25
# CA: 2019-01: time 34
# FL: 2018-07: time 28
# NJ: 2020-05: time 50
# NM: 2019-06: time 39
# OH: 2018-12: time 33
# RI: 2018-07: time 28
# VA: 2017-03: time 12
# VT: 2017-07: time 16
# WA: 2018-11: time 32

# KY: 2021-06: time 63
# AR: 2021-07: time 64
# SC: 2021-07: time 64
# CO: 2021-09: time 66


datall$group = ifelse(datall$state %in% c("AZ","CA","FL","NJ","NM","OH","RI","VA","VT","WA",
                                   "KY","AR","SC","CO"),1,0)

sum(datall$total)
sum(datall$flag7)
sum(datall[group==1,]$total)

dat_vline = data.frame(state=unique(datall$state),xline=c(NA,NA,64,25,34,66,NA,NA,NA,28,NA,NA,NA,
                                                          NA,NA,NA,NA,63,NA,NA,NA,NA,NA,NA,NA,NA,NA,
                                                          NA,NA,NA,NA,50,39,NA,NA,33,NA,NA,NA,28,64,NA,
                                                          NA,NA,NA,12,16,32,NA,NA,NA))

map = 
  ggplot(data=datall,aes(x = time,y = prop7*10,color=as.factor(group))) +
  geom_line(linewidth=1.3) +
  geom_vline(data = dat_vline, aes(xintercept = xline),linetype="dotted",linewidth=1,color="cyan3")+
  facet_geo(~ state)+
  scale_x_continuous(name="Year, 2016-2021",breaks=seq(2013,2023,1))+
  scale_y_continuous(name="Naloxone co-dispensed per 1,000 opioid prescriptions",labels = scales::comma_format()) +
  scale_colour_manual(name = "", values = c("darkgoldenrod2","cyan4"),labels=c("No mandate","Mandate"))+
  theme(plot.margin = margin(1,1,1,1, "cm"),
        panel.grid.major = element_blank(), 
        axis.title = element_text(size=15, face="bold"),
        axis.title.x = element_text(vjust=-2),
        axis.title.y = element_text(vjust=4),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size=12),
        axis.line.x = element_blank(),
        axis.line.y = element_line(colour = "black"),
        axis.ticks.x = element_blank(),
        strip.text.x = element_text(size = 12),
        plot.title = element_text(size = 15, face="bold"),
        legend.position="top",
        legend.justification='left',
        legend.text = element_text(size=15),
        legend.title = element_text(size=15),
        legend.key.width = unit(2,"cm"),
        legend.key=element_blank())

ggsave(file="Exhibit 1_Map by state_18Dec2023.svg",
       plot=map,width = 14, height = 10)





