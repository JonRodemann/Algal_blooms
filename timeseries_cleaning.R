###Data wrangling and visualization - time series for concentration measurements###
##Author: Jon Rodemann
##Date last edited: 3/18/2025

#Load in libraries
library(tidyverse)
library(lubridate)
library(plotly)
library(htmlwidgets)
library(zoo)

##So we have uploaded all of the data into the folder. I have cleaned some of the files. 
##First thing is to plot all of the easy data. So bring in:
## - Grab samples
## - flows
## - nutrients from creeks
## - Station data

c3d <- read.csv(file = 'Data/Clean/AC_MC_3day.csv') #3 day autosampler data for TN, TP
cm <- read.csv(file = 'Data/Clean/AC_MC_monthly.csv') #monthly grab samples at AC and MC for nutrients
af <- read.csv(file = 'Data/Clean/Alligator_Flow.csv') #Daily maxstage, minstage, meanstage, and flow for AC
mf <- read.csv(file = 'Data/Clean/McCormick_Flow.csv') #Daily maxstage, minstage, meanstage, and flow for MC
of <- read.csv(file = 'Data/Clean/Oyster_Flow.csv') #Daily maxstage, minstage, meanstage, and flow for Oyster Creek
wf <- read.csv(file = 'Data/Clean/Westlake_Flow.csv') #Daily meanstage and flow for West lake creek
gg <- read.csv(file = 'Data/Clean/GB_grab.csv') #monthly grab sample data in Garfield
rg <- read.csv(file = 'Data/Clean/RB_grab.csv') #monthly grab sample data in Rankin
tg <- read.csv(file = 'Data/Clean/TB_grab.csv') #monthly grab sample data in Terrapin
gs <- read.csv(file = 'Data/Clean/GB_station.csv') #Daily station data (CHL, DO, Rainfall, salinity, temperature, stage) for Garfield
ts <- read.csv(file = 'Data/Clean/TB_station.csv') #Daily station data (CHL, DO, Rainfall, salinity, temperature, stage) for Terrapin
mr <- read.csv(file = 'Data/Clean/Marsh_CHP_rain.csv') #Daily rainfall in the Marsh at CHP
gg2 <- read.csv(file = 'Data/Clean/GB_grab2.csv') #monthly grab sample from Garfield from DBHydro Insights
cc <- read.csv(file = 'Data/Clean/CC_grab.csv') #monthly grab sample from Conche channel from DBHydro Insights
ec <- read.csv(file = 'Data/Clean/ec_grab.csv') #monthly grab sample from East Cape from DBHydro Insights
jg <- read.csv(file = 'Data/John_dat.csv') #monthly grab sample from Johnson Basin from DBHydro Insights
chps <- read.csv(file = 'Data/Clean/CHP_stage.csv') #daily marsh stage at CHP

##Now we have the easy stuff in, let's clean it all up, subsample to monthly, and plot
##
head(c3d)

mon_fun1 <- function(x, y, w, z){ #for data only needed to be grouped once, x = dataset, y = date column, w is column for the mean, z = quoted name for new mean column
  b <- x %>% mutate(date = mdy({{y}})) %>% mutate(date = as.Date(format(date, '%Y-%m-01')))%>% group_by(date) %>% summarize(mean = mean({{w}}, na.rm = T)) %>% dplyr::rename(!!z := mean)
  return(b)
}

mon_fun2 <- function(x, y, p, w, z){#for data needed to be grouped twice like flow, grab sample data, x = dataset, y = date column, p = other column to group by, w is column for the mean, z = quoted name for new mean column
  b <- x %>% mutate(date = mdy({{y}})) %>% mutate(date = as.Date(format(date, '%Y-%m-01')))%>% group_by(date, {{p}}) %>% summarize(mean = mean({{w}}, na.rm = T)) %>% dplyr::rename(!!z := mean)
  return(b)
}

mctn = mon_fun1(x = c3d, y = Date, w = MC.TN..µM., z = 'mctn') %>% mutate(mctn = if_else(mctn < 0, NA, mctn))
actn = mon_fun1(x = c3d, y = Date, w = AC.TN..µM., z = 'actn') %>% mutate(actn = if_else(actn < 0, NA, actn))
mctp = mon_fun1(x = c3d, y = Date, w = MC.FIU.TP..µM., z = 'mctp') %>% mutate(mctp = if_else(mctp < 0, NA, mctp))
actp = mon_fun1(x = c3d, y = Date, w = AC.FIU.TP..µM., z = 'actp') %>% mutate(actp = if_else(actp < 0, NA, actp))
mcsal = mon_fun1(x = c3d, y = Date, w = MC.Sal..ppt., z = 'mcsal') %>% mutate(mcsal = if_else(mcsal < 0, NA, mcsal))
acsal = mon_fun1(x = c3d, y = Date, w = AC.Sal..ppt., z = 'acsal') %>% mutate(acsal = if_else(acsal < 0, NA, acsal))


c3dlist <- list(mctn, actn, mctp, actp, mcsal, acsal)
c3dm <- reduce(c3dlist, full_join, by = "date")

##final dataset for 3 day nutrients is c3dm

head(cm)

f <- cm %>%
  mutate(Date = mdy(Date),  # Convert to Date object
         month = as.Date(format(Date, "%Y-%m-01"))) %>%  # Extract year-month
  group_by(month) %>%
  summarise(across(where(is.numeric), ~mean(.x, na.rm = TRUE), .names = "mean_{.col}"))
head(f)

#rename columns
f <- f %>% rename(date = month, mctnm = mean_MC.TN..µM., actnm = mean_AC.TN..µM., mctpm = mean_MC.FIU.TP..µM., actpm = mean_AC.FIU.TP..µM., mcnn = mean_MC.N.N..µM., acnn = mean_AC.N.N..µM., mcno3 = mean_MC.NO3..µM., acno3 = mean_AC.NO3..µM., mcno2 = mean_MC.NO2..µM., acno2 = mean_AC.NO2..µM., mcnh4 = mean_MC.NH4..µM., acnh4 = mean_AC.NH4..µM., mcsrp = mean_MC.SRP..µM., acsrp = mean_AC.SRP..µM., mcdoc = mean_MC.DOC..µM., acdoc = mean_AC.DOC..µM., mcsalm = mean_MC.Sal..ppt., acsalm = mean_AC.Sal..ppt.)


cdat <- merge(c3dm, f, by = 'date')

cdat[cdat < 0] <- NA

#final dataset for creek nutrients is cdat
#let's move onto creek discharge
head(af)

aflow <- mon_fun2(af, Daily.Date, DBKEY, Data.Value, 'af') %>% filter(DBKEY != "") %>% pivot_wider(names_from = DBKEY, values_from = af) %>% rename(aflow = flow, amaxstage = maxstage, aminstage = minstage)
mflow <- mon_fun2(mf, Daily.Date, DBKEY, Data.Value, 'mf') %>% filter(DBKEY != "") %>% pivot_wider(names_from = DBKEY, values_from = mf) %>% rename(mflow = flow, mmaxstage = maxstage, mminstage = minstage, mmeanstage = meanstage)
oflow <- mon_fun2(of, Daily.Date, DBKEY, Data.Value, 'of') %>% filter(DBKEY != "") %>% pivot_wider(names_from = DBKEY, values_from = of) %>% rename(oflow = flow, omaxstage = maxstage, ominstage = minstage, omeanstage = meanstage)
wflow <- mon_fun2(wf, Daily.Date, DBKEY, Data.Value, 'wf')%>% filter(DBKEY != "") %>% pivot_wider(names_from = DBKEY, values_from = wf) %>% rename(wflow = flow, wmeanstage = meanstage)

flowlist <- list(aflow, mflow, oflow, wflow)
flow <- reduce(flowlist, full_join, by = "date")
write.csv(flow, file = 'Data/cumflow_am.csv')
#cumulative flow test
str(af)
aflow <- af %>% filter(DBKEY == 'flow') %>% mutate(date = mdy(Daily.Date)) %>% mutate(date = as.Date(format(date, '%Y-%m-01'))) %>% 
  group_by(date) %>% summarize(aflow = sum(Data.Value, na.rm = T))
mflow <- mf %>% filter(DBKEY == 'flow') %>% mutate(date = mdy(Daily.Date)) %>% mutate(date = as.Date(format(date, '%Y-%m-01'))) %>% 
  group_by(date) %>% summarize(mflow = sum(Data.Value, na.rm = T))

flowlist <- list(aflow, mflow)
flow <- reduce(flowlist, full_join, by = "date")

#final dataset for flow is flow lol
#now let's do grab samples
head(gg)

gg2dat <- mon_fun2(gg2, collectDate, parameter, value, 'mean') %>% filter(parameter != "") %>% pivot_wider(names_from = parameter, values_from = mean) #%>% rename(aflow = flow, amaxstage = maxstage, aminstage = minstage)
str(ggdat)
ggdat <- mon_fun2(gg, Collection_Date, Test.Name, Value, 'mean') %>% filter(Test.Name != "") %>% pivot_wider(names_from = Test.Name, values_from = mean) #%>% rename(aflow = flow, amaxstage = maxstage, aminstage = minstage)

colnames(ggdat) <- c('date', 'gTOC', 'trashchl', 'gDO', 'ktn', 'gNN', 'gNO3', 'gNO2', 'gTP', 'gsal', 'gturb', 'gtemp', 'gNH4', 'gAP', 'gOP', 'gsil', 'tn', 'gpH', 'gcar', 'trashchl2', 'trashchl3', 'trashchlb', 'trashchlc', 'trashph', 'gsecchi', 'con', 'gdepth', 'gchl', 'gchlb', 'gpheo', 'al', 'cal', 'chlor', 'hard', 'mg', 'pot', 'sod', 'sul', 'ds')
str(ggdat)

ggdat <- ggdat %>% dplyr::select(date, gTOC, gDO, ktn, gNN, gNO3, gNO2, gTP, gsal, gturb, gtemp, gNH4, gAP, gOP, tn, gpH, gsecchi, gdepth, gchl, gchlb) %>% mutate(gTN = coalesce(tn, ktn)) %>% dplyr::select(-tn, -ktn)

head(rg)
rgdat <- mon_fun2(rg, Collection_Date, Test.Name, Value, 'mean') %>% filter(Test.Name != "") %>% pivot_wider(names_from = Test.Name, values_from = mean) #%>% rename(aflow = flow, amaxstage = maxstage, aminstage = minstage)
str(rgdat)
colnames(rgdat) <- c('date', 'rNH4', 'rTOC', 'trashchl', 'rDO', 'ktn', 'rNN', 'rNO3', 'rNO2', 'rTP', 'rsal', 'rturb', 'rtemp', 'rAP', 'rOP', 'rsil', 'tn', 'rpH', 'rcar', 'trashchl2', 'trashchl3', 'trashchlb', 'trashchlc', 'trashph', 'rsecchi', 'con', 'rdepth', 'rchl', 'rchlb', 'rpheo', 'al', 'cal', 'chlor', 'hard', 'mr', 'pot', 'sod', 'sul', 'ds')
str(rgdat)

rgdat <- rgdat %>% dplyr::select(date, rTOC, rDO, ktn, rNN, rNO3, rNO2, rTP, rsal, rturb, rtemp, rNH4, rAP, rOP, tn, rpH, rsecchi, rdepth, rchl, rchlb) %>% mutate(rTN = coalesce(tn, ktn)) %>% dplyr::select(-tn, -ktn)

head(tg)

tgdat <- mon_fun2(tg, Collection_Date, Test.Name, Value, 'mean') %>% filter(Test.Name != "") %>% pivot_wider(names_from = Test.Name, values_from = mean) #%>% rename(aflow = flow, amaxstage = maxstage, aminstage = minstage)
str(tgdat)
colnames(tgdat) <- c('date', 'tNH4', 'tTOC', 'trashchl', 'tDO', 'ktn', 'tNN', 'tNO3', 'tNO2', 'tTP', 'tsal', 'tturb', 'ttemp', 'tAP', 'tOP', 'tsil', 'tn', 'tpH', 'tcar', 'trashchl2', 'trashchl3', 'trashchlb', 'trashchlc', 'trashph', 'tsecchi', 'con', 'tdepth', 'tchl', 'tchlb', 'tpheo', 'al', 'cal', 'chlor', 'hard', 'mt', 'pot', 'sod', 'sul', 'ds')
str(tgdat)

tgdat <- tgdat %>% dplyr::select(date, tTOC, tDO, ktn, tNN, tNO3, tNO2, tTP, tsal, tturb, ttemp, tNH4, tAP, tOP, tn, tpH, tsecchi, tdepth, tchl, tchlb) %>% mutate(tTN = coalesce(tn, ktn)) %>% dplyr::select(-tn, -ktn)

head(cc)
str(cc)

ccdat <- mon_fun2(cc, collectDate, parameter, value, 'mean') %>% filter(parameter != "") %>% pivot_wider(names_from = parameter, values_from = mean) #%>% rename(aflow = flow, amaxstage = maxstage, aminstage = minstage)
str(ccdat)
colnames(ccdat) <- c('date', 'cNH4', 'cTOC', 'cDO', 'cNN', 'cTP', 'csal', 'cturb', 'ctemp', 'cNO2', 'cOP', 'cTN', 'cpH', 'cchla')
str(ccdat)

ecdat <- mon_fun2(ec, collectDate, parameter, value, 'mean') %>% filter(parameter != "") %>% pivot_wider(names_from = parameter, values_from = mean) #%>% rename(aflow = flow, amaxstage = maxstage, aminstage = minstage)
str(ecdat)
colnames(ecdat) <- c('date', 'eNH4', 'eTOC', 'eDO', 'eNN', 'eNO2', 'eTP', 'esal', 'eturb', 'etemp', 'eTN', 'epH', 'echla')

jgdat <- mon_fun2(jg, collectDate, parameter, value, 'mean') %>% filter(parameter != "") %>% pivot_wider(names_from = parameter, values_from = mean) #%>% rename(aflow = flow, amaxstage = maxstage, aminstage = minstage)
str(jgdat)
colnames(jgdat) <- c('date', 'jNH4', 'jTOC', 'jDO', 'jNN', 'jNO2', 'jTP', 'jsal', 'jturb', 'jSOP', 'jpH', 'jTN', 'jchla')

glist <- list(ggdat, rgdat, tgdat)
gdat <- reduce(glist, full_join, by = "date")

gdat[gdat < 0] <- NA
#final grab sample dataset is gdat
#next is rainfall
head(mr)

mrdat <- mr %>% mutate(date = mdy(Daily.Date)) %>% mutate(date = as.Date(format(date, '%Y-%m-01')))%>% group_by(date) %>% summarize(sum = sum(Data.Value, na.rm = T), mean = mean(Data.Value, na.rm = T)) %>% dplyr::rename(marshtotrain = sum, marshmeanrain = mean) %>% slice(-(1:187))
mrdat[mrdat < 0] <- NA
#clean dataset for rain is mrdat

#finally it is station data
head(ts)

ts <- ts %>% dplyr::select(date, chlorophyll, DO, pH, rainfall, salinity, temperature, meanstage)
ts$chlorophyll <- as.numeric(ts$chlorophyll)
ts$DO <- as.numeric(ts$DO)
ts$pH <- as.numeric(ts$pH)
ts$rainfall <- as.numeric(ts$rainfall)
ts$salinity <- as.numeric(ts$salinity)
ts$temperature <- as.numeric(ts$temperature)
ts$meanstage <- as.numeric(ts$meanstage)

tsdat <- ts %>%
  mutate(Date = mdy(date),  # Convert to Date object
         month = as.Date(format(Date, "%Y-%m-01"))) %>%  # Extract year-month
  group_by(month) %>%
  summarise(across(where(is.numeric), ~mean(.x, na.rm = TRUE), .names = "ts{.col}"))
head(tsdat)

str(tsdat)

tsdat1 <- tsdat %>% dplyr::select(-tsmeanstage)
tsdat1[tsdat1 < 0] <- NA
tsdat2 <- tsdat %>% dplyr::select(month, tsmeanstage)

head(gs)

gs <- gs %>% dplyr::select(date, chlorophyll, DO, pH, rainfall, salinity, temperature, meanstage)
gs$chlorophyll <- as.numeric(gs$chlorophyll)
gs$DO <- as.numeric(gs$DO)
gs$pH <- as.numeric(gs$pH)
gs$rainfall <- as.numeric(gs$rainfall)
gs$salinity <- as.numeric(gs$salinity)
gs$temperature <- as.numeric(gs$temperature)
gs$meanstage <- as.numeric(gs$meanstage)

gsdat <- gs %>%
  mutate(Date = mdy(date),  # Convert to Date object
         month = as.Date(format(Date, "%Y-%m-01"))) %>%  # Extract year-month
  group_by(month) %>%
  summarise(across(where(is.numeric), ~mean(.x, na.rm = TRUE), .names = "gs{.col}"))
head(gsdat)

gsdat1 <- gsdat %>% dplyr::select(-gsmeanstage)
gsdat1[gsdat1 < 0] <- NA
gsdat2 <- gsdat %>% dplyr::select(month, gsmeanstage)

statlist <- list(tsdat1, tsdat2, gsdat1, gsdat2)
stationdat <- reduce(statlist, full_join, by = 'month') %>% rename(date = month)

#final dataset for stations is stationdat
##So we have gathered all the data together, let's put it all in one dataframe. Then we will work on the buoy data
fulist <- list(cdat, flow, gdat, mrdat, stationdat)

fulldat <- reduce(fulist, full_join, by = 'date')
str(fulldat)
fulldat <- fulldat[order(fulldat$date),]

write.csv(fulldat, file = 'coastal_data_month.csv')

#plot all with plotly

fulldat[fulldat == -99] <- NA

longdata <- fulldat %>%
  pivot_longer(cols = -date, names_to = "variable", values_to = "value")

plot <- ggplot(longdata, aes(x = date, y = value, color = variable)) +
  geom_line() +
  theme_minimal() +
  labs(title = "Time Series Overview", x = "Date", y = "Value")


p <- plot_ly(data = longdata, type = 'scatter', mode = 'lines') %>%
  add_trace(x = ~date, y = ~value, color = ~variable, colors = "Set1", split = ~variable, connectgaps = TRUE) %>%
  layout(
    title = "Timeseries of datasets in Florida Bay",
    xaxis = list(title = "Date"),
    yaxis = list(title = "Value", autorange = TRUE),
    legend = list(orientation = "h")
  )


saveWidget(p, "docs/interactive_plot.html", selfcontained = TRUE)

#marsh stage
head(chps)
chpsd = mon_fun1(x = chps, y = TIMESTAMP, w = VALUE, z = 'chp_stage')

###Time series of chlorophyll for seatrout presentation####

df_ch <- fulldat %>% dplyr::select(date, gchl, tchl, rchl) 

df_ch$chl <- rowMeans(df_ch[, c("gchl", "tchl", "rchl")], na.rm = TRUE)

df_ch$sd <- apply(df_ch[, c("gchl", "tchl", "rchl")], 1, function(x) sd(x, na.rm = TRUE))


df_ch2010 <- df_ch %>% filter(date > ymd('2010-01-01'))
df_c2010 <- df_ch %>% filter(!is.na(chl))

ggplot()+
  #scale_x_continuous(breaks=seq(1,12,1), limits = c(1,12))+
  #scale_y_continuous(breaks=seq(5,55,10), limits = c(5,55))+
  theme_classic()+
  #geom_smooth(data = CN.sal3, aes(month, mean_sal, color = year, linetype = Line), 
  #method = "loess", se = FALSE, fullrange = TRUE, size = 1)+
  geom_line(data = df_c2010, aes(date, chl),
            size = 0.5, color = 'darkgreen')+
  # geom_ribbon(data = df_c2010, aes(x= date, ymin = (chl - (1.96*sd)),
  #                                  ymax = (chl + (1.96*sd)), fill="grey85", alpha = 0.6))+
  scale_y_continuous(breaks=seq(0,30,3), limits = c(0,30))+
  scale_x_date(breaks = seq(as.Date("2010-01-01"),
                            as.Date("2024-12-31"), by = "1 year"),date_labels = "%Y")+
  labs(title = "Chlorophyll Northcentral Florida Bay", x = "Year", y = "Chlorophyll")+
  theme(axis.text = element_text(size = 10, color = "black", face = "bold"),
        legend.text = element_text(size = 10, color = "black", face = "bold"),
        axis.title = element_text(size = 16, face = "bold"), 
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5))

ggsave(filename = "Chlorophyll_2010_2024.png", 
       path = "E:/FIU/PostDoc/CESI/Final_presentation/",
       units="in", width=10, height=6, 
       dpi=300)

#Graph of garfield chlorophyll, alligator flow, alligator nutrients
df_g <- fulldat %>% dplyr::select(date, gchl, aflow, actn, actp)

df_g10 <- df_g %>% filter(date > ymd('2010-01-01'))

#names(df_g10) <- c('date', 'Garfield Chlorophyll', 'Alligator Creek Flow', 'Alligator Creek Total Nitrogen', 'Alligator Creek Total Phosphorus')

df_g10 <- df_g10 %>% filter(date < ymd('2024-05-01'))

library(zoo)

df_g10$`Garfield Chlorophyll` <- na.approx(df_g10$gchl, x = df_g10$date, na.rm = FALSE)
df_g10$`Alligator Flow` <- na.approx(df_g10$aflow, x = df_g10$date, na.rm = FALSE)
df_g10$`Garfield Total Nitrogen` <- na.approx(df_g10$actn, x = df_g10$date, na.rm = FALSE)
df_g10$`Garfield Total Phosphorus` <- na.approx(df_g10$actp, x = df_g10$date, na.rm = FALSE)

df_g1 <- df_g10 %>%
  mutate(`Garfield Chlorophyll` = (`Garfield Chlorophyll` - mean(`Garfield Chlorophyll`, na.rm = TRUE)) / 
           sd(`Garfield Chlorophyll`, na.rm = TRUE), `Alligator Flow` = (`Alligator Flow` - mean(`Alligator Flow`, na.rm = TRUE)) / 
           sd(`Alligator Flow`, na.rm = TRUE), `Alligator Total Nitrogen` = (`Garfield Total Nitrogen` - mean(`Garfield Total Nitrogen`, na.rm = TRUE)) / 
           sd(`Garfield Total Nitrogen`, na.rm = TRUE), `Alligator Total Phosphorus` = (`Garfield Total Phosphorus` - mean(`Garfield Total Phosphorus`, na.rm = TRUE)) / 
  sd(`Garfield Total Phosphorus`, na.rm = TRUE))

# ggplot()+
#   #scale_x_continuous(breaks=seq(1,12,1), limits = c(1,12))+
#   #scale_y_continuous(breaks=seq(5,55,10), limits = c(5,55))+
#   theme_classic()+
#   #geom_smooth(data = CN.sal3, aes(month, mean_sal, color = year, linetype = Line), 
#   #method = "loess", se = FALSE, fullrange = TRUE, size = 1)+
#   geom_line(data = df_g1, aes(date, `Garfield Chlorophyll`, color = 'Garfield Chlorophyll'),
#             size = 2, color = 'darkgreen', na.rm = T)+
#   geom_line(data = df_g1, aes(date, `Alligator Flow`, color = 'Alligator Flow'), size = 1, color = 'blue', na.rm = T)+
#   #geom_line(data = df_g1, aes(date, `Alligator Total Nitrogen`), size = 0.5, color = 'purple', na.rm = T)+
#   # geom_ribbon(data = df_c2010, aes(x= date, ymin = (chl - (1.96*sd)),
#   #                                  ymax = (chl + (1.96*sd)), fill="grey85", alpha = 0.6))+
#   scale_y_continuous(breaks=seq(-2, 3,1), limits = c(-2,3))+
#   scale_x_date(breaks = seq(as.Date("2010-01-01"),
#                             as.Date("2024-04-30"), by = "1 year"),date_labels = "%Y")+
#   labs(title = "Garfield Chlorophyll vs. Flow out of Alligator", x = "Year", y = "Z-scored levels")+
#   theme(axis.text = element_text(size = 10, color = "black", face = "bold"),
#         legend.text = element_text(size = 10, color = "black", face = "bold"),
#         axis.title = element_text(size = 16, face = "bold"), 
#         plot.title = element_text(size = 16, face = "bold", hjust = 0.5))

ggplot() +
  theme_classic() +
  geom_line(data = df_g1, aes(date, `Garfield Chlorophyll`, color = 'Garfield Chlorophyll'),
            size = 2, na.rm = TRUE) +
  geom_line(data = df_g1, aes(date, `Alligator Flow`, color = 'Alligator Flow'),
            size = 1, na.rm = TRUE) +
  scale_color_manual(values = c('Garfield Chlorophyll' = 'darkgreen', 
                                'Alligator Flow' = 'blue')) +
  scale_y_continuous(breaks = seq(-2, 3, 1), limits = c(-2, 3)) +
  scale_x_date(breaks = seq(as.Date("2010-01-01"),
                            as.Date("2024-04-30"), by = "1 year"),
               date_labels = "%Y") +
  labs(title = "Garfield Chlorophyll vs. Flow out of Alligator",
       x = "Year", y = "Z-scored levels", color = "Legend") +
  theme(axis.text = element_text(size = 10, color = "black", face = "bold"),
        legend.text = element_text(size = 10, color = "black", face = "bold"),
        axis.title = element_text(size = 16, face = "bold"), 
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5))

ggsave(filename = "Chlorophyll_flow.png", 
       path = "E:/FIU/PostDoc/FB_sediment_algal_blooms/Project/Imagery_proposal/",
       units="in", width=12, height=6, 
       dpi=300)

ggplot() +
  theme_classic() +
  geom_line(data = df_g1, aes(date, `Garfield Chlorophyll`, color = 'Garfield Chlorophyll'),
            size = 2, na.rm = TRUE) +
  geom_line(data = df_g1, aes(date, `Alligator Total Nitrogen`, color = 'Alligator Total Nitrogen'),
            size = 1, na.rm = TRUE) +
  scale_color_manual(values = c('Garfield Chlorophyll' = 'darkgreen', 
                                'Alligator Total Nitrogen' = 'purple')) +
  scale_y_continuous(breaks = seq(-2, 3, 1), limits = c(-2, 3)) +
  scale_x_date(breaks = seq(as.Date("2010-01-01"),
                            as.Date("2024-04-30"), by = "1 year"),
               date_labels = "%Y") +
  labs(title = "Garfield Chlorophyll vs. Total Nitrogen from Alligator",
       x = "Year", y = "Z-scored levels", color = "Legend") +
  theme(axis.text = element_text(size = 10, color = "black", face = "bold"),
        legend.text = element_text(size = 10, color = "black", face = "bold"),
        axis.title = element_text(size = 16, face = "bold"), 
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5))

ggsave(filename = "Chlorophyll_TN.png", 
       path = "E:/FIU/PostDoc/FB_sediment_algal_blooms/Project/Imagery_proposal/",
       units="in", width=12, height=6, 
       dpi=300)

ggplot() +
  theme_classic() +
  geom_line(data = df_g1, aes(date, `Garfield Chlorophyll`, color = 'Garfield Chlorophyll'),
            size = 2, na.rm = TRUE) +
  geom_line(data = df_g1, aes(date, `Alligator Total Phosphorus`, color = 'Alligator Total Phosphorus'),
            size = 1, na.rm = TRUE) +
  scale_color_manual(values = c('Garfield Chlorophyll' = 'darkgreen', 
                                'Alligator Total Phosphorus' = 'darkorange')) +
  scale_y_continuous(breaks = seq(-2, 3, 1), limits = c(-2, 3)) +
  scale_x_date(breaks = seq(as.Date("2010-01-01"),
                            as.Date("2024-04-30"), by = "1 year"),
               date_labels = "%Y") +
  labs(title = "Garfield Chlorophyll vs. Total Phosphorus from Alligator",
       x = "Year", y = "Z-scored levels", color = "Legend") +
  theme(axis.text = element_text(size = 10, color = "black", face = "bold"),
        legend.text = element_text(size = 10, color = "black", face = "bold"),
        axis.title = element_text(size = 16, face = "bold"), 
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5))

ggsave(filename = "Chlorophyll_TP.png", 
       path = "E:/FIU/PostDoc/FB_sediment_algal_blooms/Project/Imagery_proposal/",
       units="in", width=12, height=6, 
       dpi=300)

####3 day time series for nutrients, flow, station data#####
str(c3d)
actn3 <- c3d %>% dplyr::select(AC.TN..µM., Date) %>% rename(actn = AC.TN..µM.) %>% mutate(date = as.Date(Date, format = '%m/%d/%Y'))
actp3 <- c3d %>% dplyr::select(AC.FIU.TP..µM., Date) %>% rename(actp = AC.FIU.TP..µM.) %>% mutate(date = as.Date(Date, format = '%m/%d/%Y'))

str(af)
aflowd <- af %>% dplyr::filter(DBKEY == 'flow') %>% dplyr::select(Daily.Date, Data.Value) %>% 
  rename(Date = Daily.Date, acflow = Data.Value) %>% mutate(date = as.Date(Date, format = '%m/%d/%Y'))
amaxstaged <- af %>% dplyr::filter(DBKEY == 'maxstage') %>% dplyr::select(Daily.Date, Data.Value) %>% 
  rename(Date = Daily.Date, acmaxstage = Data.Value) %>% mutate(date = as.Date(Date, format = '%m/%d/%Y'))
aminstaged <- af %>% dplyr::filter(DBKEY == 'minstage') %>% dplyr::select(Daily.Date, Data.Value) %>% 
  rename(Date = Daily.Date, acminstage = Data.Value) %>% mutate(date = as.Date(Date, format = '%m/%d/%Y'))

str(gs)

gschl <- gs %>% dplyr::select(-pH) %>% mutate(date = as.Date(date, format = '%m/%d/%Y'))

actn3 <- actn3 %>% na.omit()
actp3 <- actp3 %>% na.omit()

ac3 <- merge(actn3, actp3, by = 'date') %>% dplyr::select(-c(Date.x, Date.y))

acgs3 <- merge(ac3, gschl, by = 'date')

acgsf3 <- merge(acgs3, aflowd, by = 'date') %>% dplyr::select(-Date)
acgsfmax3 <- merge(acgsf3, amaxstaged, by = 'date') %>% dplyr::select(-Date)
day3all <- merge(acgsfmax3, aminstaged, by = 'date') %>% dplyr::select(-Date)

day3all <- day3all %>% dplyr::filter(date > as.Date('01/01/2016', format = '%m/%d/%Y'))

write.csv(day3all, file = 'day3all_date.csv')

####Graphs of time series for GEER####
dat <- read.csv('coastal_data_month.csv')

library(zoo)
library(forecast)

datg <- dat %>% dplyr::select(date, acsal, mcsal, acsalm, mcsalm, actnm, mctnm, actpm, mctpm, aflow, mflow, amaxstage, mmaxstage, gsmeanstage, gspH, tspH, tsmeanstage)
datg$date <- ymd(datg$date)
datg <- datg %>% filter(!is.na(date))

#acsal
acsal <- datg %>% dplyr::select(date, acsal) %>% filter(date > ymd('2009-02-01')) %>% filter(date < ymd('2024-06-01')) %>% mutate(acsal = na.approx(acsal, x = date))

plot <- ggplot(acsal, aes(x = date, y = acsal)) +
  geom_line(na.rm = T)
plot

summary(lm(acsal~date, data = acsal))

ts_acsal <- ts(acsal$acsal, start = c(2009, 03), frequency = 12)
plot(ts_acsal)

fit <- tslm(ts_acsal ~ trend)
summary(fit)

decomp <- decompose(ts_acsal)  # for additive series
plot(decomp)

#mcsal
mcsal <- datg %>% dplyr::select(date, mcsal) %>% filter(date > ymd('2008-11-01')) %>% filter(date < ymd('2024-06-01')) %>% mutate(mcsal = na.approx(mcsal, x = date))

plot <- ggplot(mcsal, aes(x = date, y = mcsal)) +
  geom_line(na.rm = T)
plot

summary(lm(mcsal~date, data = mcsal))

#acsalm
acsalm <- datg %>% dplyr::select(date, acsalm) %>% filter(date > ymd('2009-03-01')) %>% filter(date < ymd('2024-06-01')) %>% mutate(acsalm = na.approx(acsalm, x = date))

plot <- ggplot(acsalm, aes(x = date, y = acsalm)) +
  geom_line(na.rm = T)
plot

summary(lm(acsalm~date, data = acsalm))

#mcsalm
mcsalm <- datg %>% dplyr::select(date, mcsalm) %>% filter(date > ymd('2008-11-01')) %>% filter(date < ymd('2024-06-01')) %>% mutate(mcsalm = na.approx(mcsalm, x = date))

plot <- ggplot(mcsalm, aes(x = date, y = mcsalm)) +
  geom_line(na.rm = T)
plot

summary(lm(mcsalm~date, data = mcsalm))

#actnm
actnm <- datg %>% dplyr::select(date, actnm) %>% filter(date > ymd('2009-03-01')) %>% filter(date < ymd('2024-06-01')) %>% mutate(actnm = na.approx(actnm, x = date))

plot <- ggplot(actnm, aes(x = date, y = actnm)) +
  geom_line(na.rm = T)
plot

summary(lm(actnm~date, data = actnm))

#mctnm
mctnm <- datg %>% dplyr::select(date, mctnm) %>% filter(date > ymd('2008-11-01')) %>% filter(date < ymd('2024-06-01')) %>% mutate(mctnm = na.approx(mctnm, x = date))

plot <- ggplot(mctnm, aes(x = date, y = mctnm)) +
  geom_line(na.rm = T)
plot

summary(lm(mctnm~date, data = mctnm))

#actpm
actpm <- datg %>% dplyr::select(date, actpm) %>% filter(date > ymd('2009-03-01')) %>% filter(date < ymd('2024-06-01')) %>% mutate(actpm = na.approx(actpm, x = date)) %>% mutate(actpm = if_else(actpm > 10, 7.5, actpm))

plot <- ggplot(actpm, aes(x = date, y = actpm)) +
  geom_line(na.rm = T)
plot

summary(lm(actpm~date, data = actpm))

#mctpm
mctpm <- datg %>% dplyr::select(date, mctpm) %>% filter(date > ymd('2008-11-01')) %>% filter(date < ymd('2024-06-01')) %>% mutate(mctpm = na.approx(mctpm, x = date))

plot <- ggplot(mctpm, aes(x = date, y = mctpm)) +
  geom_line(na.rm = T)
plot

summary(lm(mctpm~date, data = mctpm))

#aflow
aflow <- datg %>% dplyr::select(date, aflow) %>% filter(date > ymd('2007-03-01')) %>% mutate(aflow = na.approx(aflow, x = date))

plot <- ggplot(aflow, aes(x = date, y = aflow)) +
  geom_line(na.rm = T)
plot

summary(lm(aflow~date, data = aflow))

#mflow
mflow <- datg %>% dplyr::select(date, mflow) %>% filter(date > ymd('1995-09-01')) %>% mutate(mflow = na.approx(mflow, x = date))

plot <- ggplot(mflow, aes(x = date, y = mflow)) +
  geom_line(na.rm = T)
plot

summary(lm(mflow~date, data = mflow))

#amaxstage
amaxstage <- datg %>% dplyr::select(date, amaxstage) %>% filter(date > ymd('2007-03-01')) %>% mutate(amaxstage = na.approx(amaxstage, x = date))

plot <- ggplot(amaxstage, aes(x = date, y = amaxstage)) +
  geom_line(na.rm = T)
plot

summary(lm(amaxstage~date, data = amaxstage))

#mmaxstage
mmaxstage <- datg %>% dplyr::select(date, mmaxstage) %>% filter(date > ymd('1995-09-01')) %>% mutate(mmaxstage = na.approx(mmaxstage, x = date))

plot <- ggplot(mmaxstage, aes(x = date, y = mmaxstage)) +
  geom_line(na.rm = T)
plot

summary(lm(mmaxstage~date, data = mmaxstage))

#gsmeanstage
gsmeanstage <- datg %>% dplyr::select(date, gsmeanstage) %>% filter(date > ymd('2010-12-01')) %>% filter(date < ymd('2024-12-01')) %>% mutate(gsmeanstage = na.approx(gsmeanstage, x = date))

plot <- ggplot(gsmeanstage, aes(x = date, y = gsmeanstage)) +
  geom_line(na.rm = T)
plot

summary(lm(gsmeanstage~date, data = gsmeanstage))

#tsmeanstage
tsmeanstage <- datg %>% dplyr::select(date, tsmeanstage) %>% filter(date > ymd('2010-12-01')) %>% filter(date < ymd('2024-12-01')) %>% mutate(tsmeanstage = na.approx(tsmeanstage, x = date))

plot <- ggplot(tsmeanstage, aes(x = date, y = tsmeanstage)) +
  geom_line(na.rm = T)
plot

summary(lm(tsmeanstage~date, data = tsmeanstage))

#gspH
gspH <- datg %>% dplyr::select(date, gspH) %>% filter(date > ymd('2011-01-01')) %>% filter(date < ymd('2024-12-01')) %>% mutate(gspH = na.approx(gspH, x = date))

plot <- ggplot(gspH, aes(x = date, y = gspH)) +
  geom_line(na.rm = T)
plot


gpH <- datg %>% dplyr::select(date, gpH) %>% filter(date > ymd('2011-01-01')) %>% filter(date < ymd('2024-12-01')) %>% mutate(gspH = na.approx(gspH, x = date))

plot <- ggplot(gspH, aes(x = date, y = gspH)) +
  geom_line(na.rm = T)
plot
summary(lm(gspH~date, data = gspH))

#tspH
tspH <- datg %>% dplyr::select(date, tspH) %>% filter(date > ymd('2010-12-01')) %>% filter(date < ymd('2024-12-01')) %>% mutate(tspH = na.approx(tspH, x = date))

plot <- ggplot(tspH, aes(x = date, y = tspH)) +
  geom_line(na.rm = T)
plot

summary(lm(tspH~date, data = tspH))

#Significant trends = TN, TP, Stage for all 4, and pH
#Let's graph!

plot  <- ggplot(actnm, aes(x = date, y = actnm)) +
  geom_line(na.rm = T)+
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  geom_vline(xintercept = ymd('2015-07-01'), color = 'darkred', linetype = 'dashed')+
  geom_vline(xintercept = ymd('2017-09-01'), color = 'darkred', linetype = 'dashed')+
  labs(x = "Date", y = "Total Nitrogen")+
  theme_classic() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  
plot

ggsave(filename = 'plots/GEER/actn.png', height = 4, width = 6)

plot  <- ggplot(mctnm, aes(x = date, y = mctnm)) +
  geom_line(na.rm = T)+
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  geom_vline(xintercept = ymd('2015-07-01'), color = 'darkred', linetype = 'dashed')+
  geom_vline(xintercept = ymd('2017-09-01'), color = 'darkred', linetype = 'dashed')+
  labs(x = "Date", y = "Total Nitrogen")+
  theme_classic() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  
plot

ggsave(filename = 'plots/GEER/mctn.png', height = 4, width = 6)

plot  <- ggplot(actpm, aes(x = date, y = actpm)) +
  geom_line(na.rm = T)+
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  geom_vline(xintercept = ymd('2015-07-01'), color = 'darkred', linetype = 'dashed')+
  geom_vline(xintercept = ymd('2017-09-01'), color = 'darkred', linetype = 'dashed')+
  labs(x = "Date", y = "Total Phosphorus")+
  theme_classic() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  
plot

ggsave(filename = 'plots/GEER/actp.png', height = 4, width = 6)

plot  <- ggplot(mctpm, aes(x = date, y = mctpm)) +
  geom_line(na.rm = T)+
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  geom_vline(xintercept = ymd('2015-07-01'), color = 'darkred', linetype = 'dashed')+
  geom_vline(xintercept = ymd('2017-09-01'), color = 'darkred', linetype = 'dashed')+
  labs(x = "Date", y = "Total Phosphorus")+
  theme_classic() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  
plot

ggsave(filename = 'plots/GEER/mctp.png', height = 4, width = 6)

plot  <- ggplot(amaxstage, aes(x = date, y = amaxstage)) +
  geom_line(na.rm = T)+
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  geom_vline(xintercept = ymd('2015-07-01'), color = 'darkred', linetype = 'dashed')+
  geom_vline(xintercept = ymd('2017-09-01'), color = 'darkred', linetype = 'dashed')+
  labs(x = "Date", y = "Stage")+
  theme_classic() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  
plot

ggsave(filename = 'plots/GEER/acstage.png', height = 4, width = 6)

plot  <- ggplot(mmaxstage, aes(x = date, y = mmaxstage)) +
  geom_line(na.rm = T)+
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  geom_vline(xintercept = ymd('2015-07-01'), color = 'darkred', linetype = 'dashed')+
  geom_vline(xintercept = ymd('2017-09-01'), color = 'darkred', linetype = 'dashed')+
  labs(x = "Date", y = "Stage")+
  theme_classic() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  
plot

ggsave(filename = 'plots/GEER/mcstage.png', height = 4, width = 6)

plot  <- ggplot(gsmeanstage, aes(x = date, y = gsmeanstage)) +
  geom_line(na.rm = T)+
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  geom_vline(xintercept = ymd('2015-07-01'), color = 'darkred', linetype = 'dashed')+
  geom_vline(xintercept = ymd('2017-09-01'), color = 'darkred', linetype = 'dashed')+
  labs(x = "Date", y = "Stage")+
  theme_classic() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  
plot

ggsave(filename = 'plots/GEER/gstage.png', height = 4, width = 6)

plot  <- ggplot(tsmeanstage, aes(x = date, y = tsmeanstage)) +
  geom_line(na.rm = T)+
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  geom_vline(xintercept = ymd('2015-07-01'), color = 'darkred', linetype = 'dashed')+
  geom_vline(xintercept = ymd('2017-09-01'), color = 'darkred', linetype = 'dashed')+
  labs(x = "Date", y = "Stage")+
  theme_classic() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  
plot

ggsave(filename = 'plots/GEER/tstage.png', height = 4, width = 6)

plot  <- ggplot(gspH, aes(x = date, y = gspH)) +
  geom_line(na.rm = T)+
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  geom_vline(xintercept = ymd('2015-07-01'), color = 'darkred', linetype = 'dashed')+
  geom_vline(xintercept = ymd('2017-09-01'), color = 'darkred', linetype = 'dashed')+
  labs(x = "Date", y = "Stage")+
  theme_classic() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  
plot

ggsave(filename = 'plots/GEER/gpH.png', height = 4, width = 6)

plot  <- ggplot(tspH, aes(x = date, y = tspH)) +
  geom_line(na.rm = T)+
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  geom_vline(xintercept = ymd('2015-07-01'), color = 'darkred', linetype = 'dashed')+
  geom_vline(xintercept = ymd('2017-09-01'), color = 'darkred', linetype = 'dashed')+
  labs(x = "Date", y = "Stage")+
  theme_classic() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  
plot

ggsave(filename = 'plots/GEER/tpH.png', height = 4, width = 6)

####Adding lagged data for EDM analysis####
##Monthly
data_all <- read.csv(file = 'coastal_data_month.csv')
head(dat)
#clean and add in missing data

dat <- dat %>% dplyr::select(-c(oflow, omaxstage, omeanstage, ominstage, wflow, wmeanstage, gNN, gNO3, gNO2, gAP, gOP, rNN, rNO3, rNO2, rAP, rOP, gchlb, rchlb, tNN, tNO3, tNO2, tAP, tOP, tchlb))

str(dat)

dat <- dat %>% dplyr::filter(date > ymd('2011-01-01'))
dat <- dat %>% dplyr::filter(date < ymd('2023-02-01'))

dat <- dat %>% dplyr::select(-c(mcnn, acnn, mcno3, acno3, mcno2, acno2, mcsrp, acsrp))

dat_int <- dat %>% dplyr::select(-date) %>% 
  mutate(across(everything(), ~ na.approx(., na.rm = FALSE)))

str(dat_int)

dat_int <- dat_int %>% mutate(actn = (if_else(actn > 300, 300, actn)))

#now add some lagged columns

dat_inc <- dat_int %>% mutate(across(everything(), ~. - mean(., na.rm = F)))
str(dat_inc)

#####Isolation of dissolved nutreints for Jenny####
dat <- read.csv('coastal_data_month.csv')
ggdat <- ggdat %>% mutate(gNH4 = if_else(gNH4 < 0, 0, gNH4))
ggplot(ggdat)+
  geom_line(aes(x = date, y = gNH4))+
  theme_classic()
ggdat1 <- ggdat %>% dplyr::filter(date >= ymd('2016-02-01'))
ggplot(ggdat1)+
  geom_line(aes(x = date, y = gNH4))+
  theme_classic()

jgdat1 <- jgdat %>% dplyr::filter(date >= ymd('2016-02-01'))
ggplot(jgdat1)+
  geom_line(aes(x = date, y = jchla))+
  theme_classic()

ggplot(ggdat1)+
  geom_line(aes(x = date, y = gTP))+
  theme_classic()

##Adding chl grab samples and wind from whipray to coastal month data
dat <- read.csv('coastal_data_month.csv')

garchl <- read.csv('Data/Garfield_chl_grab.csv')
terchl <- read.csv('Data/Terrapin_chl_grab.csv')
wbwind <- read.csv('Data/WB_wind_data.csv')

str(garchl)
str(wbwind)

wbwind$dir <- as.numeric(wbwind$dir)
wbwind$speed <- as.numeric(wbwind$speed)

mon_fun1 <- function(x, y, w, z){ #for data only needed to be grouped once, x = dataset, y = date column, w is column for the mean, z = quoted name for new mean column
  b <- x %>% mutate(date = mdy({{y}})) %>% mutate(date = as.Date(format(date, '%Y-%m-01')))%>% group_by(date) %>% summarize(mean = mean({{w}}, na.rm = T)) %>% dplyr::rename(!!z := mean)
  return(b)
}

garchl1 = mon_fun1(x = garchl, y = Date, w = Average, z = 'gargrabchl') %>% mutate(gargrabchl = if_else(gargrabchl < 0, NA, gargrabchl))
terchl1 = mon_fun1(x = terchl, y = Date, w = Average, z = 'tergrabchl') %>% mutate(tergrabchl = if_else(tergrabchl < 0, NA, tergrabchl))
wbwinddir <- mon_fun1(x = wbwind, y = date, w = dir, z = 'wbwinddir')
wbwindspeed <- mon_fun1(x = wbwind, y = date, w = speed, z = 'wbwindspeed')

str(garchl1)
str(dat)
dat$date <- as.Date(dat$date)
cdm <- dat %>% left_join(garchl1, by = 'date') %>% left_join(terchl1, by = 'date') %>% left_join(wbwinddir, by = 'date') %>% left_join(wbwindspeed, by = 'date')
cdm <- cdm %>% mutate(gargrabchl = if_else(gargrabchl > 100, 56.48, gargrabchl))

write.csv(file = 'coastal_data_month2.csv', cdm)

head(garchl1)

garchl1 <- garchl1 %>% mutate(gargrabchl = if_else(gargrabchl > 100, 56.48, gargrabchl)) %>% mutate(gargrabchl = na.approx(gargrabchl))
gc <- cdm %>% dplyr::select(c(date, gargrabchl)) %>% dplyr::filter(date >= as.Date('2010-05-01')) %>% mutate(gargrabchl = na.approx(gargrabchl))

ggplot()+
  #scale_x_continuous(breaks=seq(1,12,1), limits = c(1,12))+
  #scale_y_continuous(breaks=seq(5,55,10), limits = c(5,55))+
  theme_classic()+
  #geom_smooth(data = CN.sal3, aes(month, mean_sal, color = year, linetype = Line), 
  #method = "loess", se = FALSE, fullrange = TRUE, size = 1)+
  geom_line(data = gc, aes(date, gargrabchl),
            linewidth = 0.5, color = 'darkgreen')+
  # geom_ribbon(data = df_c2010, aes(x= date, ymin = (chl - (1.96*sd)),
  #                                  ymax = (chl + (1.96*sd)), fill="grey85", alpha = 0.6))+
  scale_y_continuous(breaks=seq(0,60,5), limits = c(0,60))+
  scale_x_date(breaks = seq(as.Date("2010-05-01"),
                            as.Date("2024-12-31"), by = "1 year"),date_labels = "%Y")+
  labs(title = "Chlorophyll Garfield", x = "Year", y = "Chlorophyll")+
  theme(axis.text = element_text(size = 10, color = "black", face = "bold"),
        legend.text = element_text(size = 10, color = "black", face = "bold"),
        axis.title = element_text(size = 16, face = "bold"), 
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5))

ggsave(filename = 'plots/garfield_grab_samples.png', width = 8, height = 4)

head(cdm)

##Adding updated area to coastal month data
dat <- read.csv('coastal_data_month2.csv')
dat$date <- ymd(dat$date)
area <- read.csv('Data/Clean/sat_dat_usf_updated.csv')

str(area)

area1 <- area %>%
  mutate(
    # Extract the first 7 characters (assuming format like "YYYY-MM")
    # Paste "-01" to set the day to the first of the month, then convert to Date object
    date = ymd(paste0(substr(source_file, 1, 7), "-01"))
  ) %>%
  # Keep only the newly created 'date' column and rename 'total_artea_m2' to 'area_updated'
  select(
    date,
    area_updated = total_area_m2
  )

# View the first few rows of the cleaned data
head(area1)
str(area1)

ggplot(area1)+
  geom_line(aes(x = date, y = area_updated))+
  theme_classic()

str(garchl1)
str(dat)
dat$date <- as.Date(dat$date)
cdm <- dat %>% left_join(area1, by = 'date')
cdm <- cdm %>% mutate(gargrabchl = if_else(gargrabchl > 100, 56.48, gargrabchl))

write.csv(file = 'coastal_data_month3.csv', cdm)
