# Ecosystem Dynamics and Causality
# Rodemann - algal blooms CCM
# Load libraries
library(rEDM)
library(tidyverse)
library(future.apply)
library(rlang)

# Load data
dat1 <- read.csv("SSA_run4_dates.csv")
datsat <- read.csv('SSA_sat_dates.csv')
datwind <- read.csv('SSA_wind_dates.csv')
datflow <- read.csv('SSA_flowcum.csv')
datcc <- read.csv('SSA_cc.csv')
datgnh4 <- read.csv('SSA_gnh4.csv')
datec <- read.csv('SSA_ec.csv')
datdc <- read.csv('SSA_dc_sentinel.csv')
datjg <- read.csv('SSA_jg.csv')
datchpstage <- read.csv('SSA_chpstage.csv')
datgrabwind <- read.csv('SSA_chlgrabwbwind.csv')
datloads <- read.csv('SSA_loads.csv')
datarea <- read.csv('SSA_area_updated.csv')
colnames( dat )

datsat <- datsat %>% dplyr::select(-date)
datwind <- datwind %>% dplyr::select(-date)


dat <- cbind(dat, datsat)
dat <- cbind(dat, datwind)
dat <- cbind(dat, datflow)
dat <- cbind(dat, datcc)
dat <- cbind(dat, datgnh4)
dat <- cbind(dat, datec)
dat <- cbind(dat, datdc)
dat <- cbind(dat, datjg)
dat <- cbind(dat, datchpstage)
dat <- cbind(dat, datgrabwind)
dat <- cbind(dat, datloads)
dat <- cbind(dat, datarea)
names(dat)
dat <- dat %>% dplyr::select(-X)
ggplot(dat)+
  geom_line(aes(x = ymd(date), y = gtnload))+
  theme_classic()

# Select variables for CCM test
y <- "gargrabchl"  # effect
x <- "aflow"  # cause
df1 <- dat[,c("date",x,y)] |> na.omit()
df1$date <- df1$date |> ymd() # format dates
df1[,c(2,3)] <- apply( df1[,c(2,3)], 2, scale )  # scale signals to mean=0, sd=1
dim( df1 )

# Run CCM and plot results
ccm <- CCM( dataFrame = df1,
            E = 2,   # embedding dimension
            tau = -1,   # embedding delay
            exclusionRadius = 3,   # Theiler window
            target = x,   # prediction target (cause)
            columns = y,   # library (effect) 
            libSizes = "6 84 6",  # string for sequence 'from, to, by'
            sample = 100,   # number of replicate tests at each libSize
            showPlot = TRUE,
            parameterList = TRUE,
            includeData = TRUE
            )

# Output: CCM summary table
ccm$LibMeans

# Output: Results for each 'y xmap x' test
ccm$CCM1_PredictStat |> tail()


# A nicer plot for 'y xmap x' tests
#png("E:/FIU/PostDoc/FB_sediment_algal_blooms/Project/Data/Figures_EDM/area_gsmeanstage.png", width = 800, height = 600, res = 100)
plot( x = ccm$LibMeans$LibSize,
      y = ccm$LibMeans[,2],
      main = 'Rankin Chlorophyll xmap Marsh Stage',
      ylab = "Prediction skill", xlab = "Library size",
      ylim = range( 0, range(ccm$LibMeans[,2]), 1 ),
      type = 'l', col = 1, lwd = 1 )
  # grid lines
  abline( h = axTicks(2), col = rgb(0,0,0,0.2) )
  abline( v = axTicks(1), col = rgb(0,0,0,0.2) )
  abline( h = 0 )
  # results of individual tests
  points( x = ccm$CCM1_PredictStat$LibSize,
          y = ccm$CCM1_PredictStat$rho, 
          pch = 16, col = rgb(1,0,0,0.1)
          )
  # Redraw mean prediction skill curve
  lines( x = ccm$LibMeans$LibSize,
         y = ccm$LibMeans[,2],
         lwd = 3, col = 1 )

  make_ccm_plot <- function(ccm, x, y) {
    plot(
      x = ccm$LibMeans$LibSize,
      y = ccm$LibMeans[, 2],
      main = paste(y, 'xmap', x),
      ylab = "Prediction skill",
      xlab = "Library size",
      ylim = range(0, range(ccm$LibMeans[, 2]), 1),
      type = 'l', col = 1, lwd = 1
    )
    
    # Grid lines
    abline(h = axTicks(2), col = rgb(0, 0, 0, 0.2))
    abline(v = axTicks(1), col = rgb(0, 0, 0, 0.2))
    abline(h = 0)
    
    # Results of individual tests
    points(
      x = ccm$CCM1_PredictStat$LibSize,
      y = ccm$CCM1_PredictStat$rho,
      pch = 16, col = rgb(1, 0, 0, 0.1)
    )
    
    # Redraw mean prediction skill curve
    lines(
      x = ccm$LibMeans$LibSize,
      y = ccm$LibMeans[, 2],
      lwd = 3, col = 1
    )
  }
  
  # Then you can call it as:

  #dev.off()
  
  #Loops for area
  loopccmlaglead <- function(dat, x, y, z, e, t, er){ # x = cause (string), y = effect (string)
    
    df1 <- dat %>%
      dplyr::select(date, !!sym(x), !!sym(y)) %>%
      dplyr::rename(xvar = !!sym(x), yvar = !!sym(y))  # consistent column names for lag and ccm
    
    df1$date <- ymd(df1$date)
    df1[, c("xvar", "yvar")] <- scale(df1[, c("xvar", "yvar")])
    
    df <- data.frame('laglead' = NA, 'pred' = NA, 'sdpred' = NA)
    
    for(i in 0:z){
      df2 <- df1 %>%
        mutate(ll = lag(xvar, i)) %>%
        dplyr::select(date, yvar, ll) %>%
        drop_na()
      libsize_str <- paste("6", nrow(df2)-12, "6")
      ccm <- CCM(dataFrame = df2,
                 E = e, # embedding dimension
                 tau = -t, # embedding delay
                 exclusionRadius = er,  # Theiler window
                 target = "ll",       
                 libSizes = libsize_str,
                 columns = 'yvar',
                 sample = 100,
                 showPlot = FALSE,
                 parameterList = TRUE,
                 includeData = TRUE)
      vals <- ccm$LibMeans[ccm$LibMeans[,1] >= 60, 2]
      df_ccm <- data.frame('laglead' = -i,
                           'pred' = ccm$LibMeans[nrow(ccm$LibMeans),2],
                           'sdpred' = sd(vals))
      
      df <- rbind(df, df_ccm)
    }
    for(i in 0:z){
      df2 <- df1 %>%
        mutate(ll = lead(xvar, i)) %>%
        dplyr::select(date, yvar, ll) %>%
        drop_na()
      libsize_str <- paste("6", nrow(df2)-12, "6")
      ccm <- CCM(dataFrame = df2,
                 E = e, # embedding dimension
                 tau = -t, # embedding delay
                 exclusionRadius = er,  # Theiler window
                 target = "ll",       
                 libSizes = libsize_str,
                 columns = 'yvar',
                 sample = 100,
                 showPlot = FALSE,
                 parameterList = TRUE,
                 includeData = TRUE)
      vals <- ccm$LibMeans[ccm$LibMeans[,1] >= 60, 2]
      df_ccm <- data.frame('laglead' = i,
                           'pred' = ccm$LibMeans[nrow(ccm$LibMeans),2],
                           'sdpred' = sd(vals))
      
      df <- rbind(df, df_ccm)
    }
    df <- df %>% distinct(laglead, .keep_all = T) %>% drop_na()
    return(df)
  }
  
  loopccmlaglead_gtp <- function(dat, x, y, z, e, t, er){ # x = cause (string), y = effect (string)
    
    df1 <- dat %>%
      dplyr::select(date, !!sym(x), !!sym(y)) %>%
      dplyr::rename(xvar = !!sym(x), yvar = !!sym(y))  # consistent column names for lag and ccm
    
    df1$date <- ymd(df1$date)
    df1[, c("xvar", "yvar")] <- scale(df1[, c("xvar", "yvar")])
    
    df <- data.frame('laglead' = NA, 'pred' = NA, 'sdpred' = NA)
    
    for(i in 0:z){
      df2 <- df1 %>%
        mutate(ll = lag(xvar, i)) %>%
        dplyr::select(date, yvar, ll) %>%
        drop_na()
      libsize_str <- paste("6", '52', "6")
      ccm <- CCM(dataFrame = df2,
                 E = e, # embedding dimension
                 tau = -t, # embedding delay
                 exclusionRadius = er,  # Theiler window
                 target = "ll",       
                 libSizes = libsize_str,
                 columns = 'yvar',
                 sample = 100,
                 showPlot = FALSE,
                 parameterList = TRUE,
                 includeData = TRUE)
      vals <- ccm$LibMeans[ccm$LibMeans[,1] >= 48, 2]
      df_ccm <- data.frame('laglead' = -i,
                           'pred' = ccm$LibMeans[nrow(ccm$LibMeans),2],
                           'sdpred' = sd(vals))
      
      df <- rbind(df, df_ccm)
    }
    for(i in 0:z){
      df2 <- df1 %>%
        mutate(ll = lead(xvar, i)) %>%
        dplyr::select(date, yvar, ll) %>%
        drop_na()
      libsize_str <- paste("6", '52', "6")
      ccm <- CCM(dataFrame = df2,
                 E = e, # embedding dimension
                 tau = -t, # embedding delay
                 exclusionRadius = er,  # Theiler window
                 target = "ll",       
                 libSizes = libsize_str,
                 columns = 'yvar',
                 sample = 100,
                 showPlot = FALSE,
                 parameterList = TRUE,
                 includeData = TRUE)
      vals <- ccm$LibMeans[ccm$LibMeans[,1] >= 48, 2]
      df_ccm <- data.frame('laglead' = i,
                           'pred' = ccm$LibMeans[nrow(ccm$LibMeans),2],
                           'sdpred' = sd(vals))
      
      df <- rbind(df, df_ccm)
    }
    df <- df %>% distinct(laglead, .keep_all = T) %>% drop_na()
    return(df)
  }
  #Function works! Let's run some CCMs - area first. e = 3, t = 4, er = 5
  actparea <- loopccmlaglead(dat, 'actp', 'mean_area', 12,3,4,5)
  speedarea <- loopccmlaglead(dat, 'speed', 'mean_area', 12,3,4,5)
  dirarea <- loopccmlaglead(dat, 'dir', 'mean_area', 12,3,4,5)
  aflowarea <- loopccmlaglead(dat, 'aflow', 'mean_area', 12,3,4,5)
  mflowarea <- loopccmlaglead(dat, 'mflow', 'mean_area', 12,3,4,5)
  mcdocarea <- loopccmlaglead(dat, 'mcdoc', 'mean_area', 12,3,4,5)
  acdocarea <- loopccmlaglead(dat, 'acdoc', 'mean_area', 12,3,4,5)
  amaxstagearea <- loopccmlaglead(dat, 'amaxstage', 'mean_area', 12,3,4,5)
  mmaxstagearea <- loopccmlaglead(dat, 'mmaxstage', 'mean_area', 12,3,4,5)
  rchlarea <- loopccmlaglead(dat, 'rchl', 'mean_area', 12,3,4,5)
  rTNarea <- loopccmlaglead(dat, 'rTN', 'mean_area', 12,3,4,5)
  marshmeanrainarea <- loopccmlaglead(dat, 'marshmeanrain', 'mean_area', 12,3,4,5)
  gsmeanstagearea <- loopccmlaglead(dat, 'gsmeanstage', 'mean_area', 12,3,4,5)
  mctnarea <- loopccmlaglead(dat, 'mctn', 'mean_area', 12,3,4,5)
  actnarea <- loopccmlaglead(dat, 'actn', 'mean_area', 12,3,4,5)
  gTParea <- loopccmlaglead(dat, 'gTP', 'mean_area', 12,3,4,5)
  gTNarea <- loopccmlaglead(dat, 'gTN', 'mean_area', 12,3,4,5)
  rTParea <- loopccmlaglead(dat, 'rTP', 'mean_area', 12,3,4,5)
  northingarea <- loopccmlaglead(dat, 'northing', 'mean_area', 12,3,4,5)
  gchlarea <- loopccmlaglead(dat, 'gchl', 'mean_area', 12,3,4,5)
  gsalarea <- loopccmlaglead(dat, 'gsal', 'mean_area', 12,3,4,5)
  rsalarea <- loopccmlaglead(dat, 'rsal', 'mean_area', 12,3,4,5)
  gTOCarea <- loopccmlaglead(dat, 'gTOC', 'mean_area', 12,3,4,5)
  rTOCarea <- loopccmlaglead(dat, 'rTOC', 'mean_area', 12,3,4,5)
  rpHarea <- loopccmlaglead(dat, 'rpH', 'mean_area', 12,3,4,5)
  gpHarea <- loopccmlaglead(dat, 'gpH', 'mean_area', 12,3,4,5)
  gsrainfallarea <- loopccmlaglead(dat, 'gsrainfall', 'mean_area', 12,3,4,5)
  acnh4area <- loopccmlaglead(dat, 'acnh4', 'mean_area', 12,3,4,5)
  aflowcumarea <- loopccmlaglead(dat, 'aflow_cum', 'mean_area', 12,3,4,5)
  gnh4area <- loopccmlaglead(dat, 'gNH4', 'mean_area', 12,3,4,5)
  cnh4area <- loopccmlaglead(dat, 'cNH4', 'mean_area', 12,3,4,5)
  cTOCarea <- loopccmlaglead(dat, 'cTOC', 'mean_area', 12,3,4,5)
  cDOarea <- loopccmlaglead(dat, 'cDO', 'mean_area', 12,3,4,5)
  cTParea <- loopccmlaglead(dat, 'cTP', 'mean_area', 12,3,4,5)
  csalarea <- loopccmlaglead(dat, 'csal', 'mean_area', 12,3,4,5)
  cturbarea <- loopccmlaglead(dat, 'cturb', 'mean_area', 12,3,4,5)
  ctemparea <- loopccmlaglead(dat, 'ctemp', 'mean_area', 12,3,4,5)
  cTNarea <- loopccmlaglead(dat, 'cTN', 'mean_area', 12,3,4,5)
  cpHarea <- loopccmlaglead(dat, 'cpH', 'mean_area', 12,3,4,5)
  cchlarea <- loopccmlaglead(dat, 'cchl', 'mean_area', 12,3,4,5)
  enh4area <- loopccmlaglead(dat, 'eNH4', 'mean_area', 12,3,4,5)
  eTOCarea <- loopccmlaglead(dat, 'eTOC', 'mean_area', 12,3,4,5)
  eDOarea <- loopccmlaglead(dat, 'eDO', 'mean_area', 12,3,4,5)
  eTParea <- loopccmlaglead(dat, 'eTP', 'mean_area', 12,3,4,5)
  esalarea <- loopccmlaglead(dat, 'esal', 'mean_area', 12,3,4,5)
  eturbarea <- loopccmlaglead(dat, 'eturb', 'mean_area', 12,3,4,5)
  etemparea <- loopccmlaglead(dat, 'etemp', 'mean_area', 12,3,4,5)
  eTNarea <- loopccmlaglead(dat, 'eTN', 'mean_area', 12,3,4,5)
  epHarea <- loopccmlaglead(dat, 'epH', 'mean_area', 12,3,4,5)
  echlarea <- loopccmlaglead(dat, 'echl', 'mean_area', 12,3,4,5)
  dcbrarea <- loopccmlaglead(dat, 'dcbr', 'mean_area', 12,3,4,5)
  dcbrearea <- loopccmlaglead(dat, 'dcbre', 'mean_area', 12,3,4,5)
  jnh4area <- loopccmlaglead(dat, 'jNH4', 'mean_area', 12,3,4,5)
  jTOCarea <- loopccmlaglead(dat, 'jTOC', 'mean_area', 12,3,4,5)
  jDOarea <- loopccmlaglead(dat, 'jDO', 'mean_area', 12,3,4,5)
  jTParea <- loopccmlaglead(dat, 'jTP', 'mean_area', 12,3,4,5)
  jsalarea <- loopccmlaglead(dat, 'jsal', 'mean_area', 12,3,4,5)
  jturbarea <- loopccmlaglead(dat, 'jturb', 'mean_area', 12,3,4,5)
  jTNarea <- loopccmlaglead(dat, 'jTN', 'mean_area', 12,3,4,5)
  jpHarea <- loopccmlaglead(dat, 'jpH', 'mean_area', 12,3,4,5)
  jchlarea <- loopccmlaglead(dat, 'jchl', 'mean_area', 12,3,4,5)
  wbwinddirarea <- loopccmlaglead(dat, 'wbwinddir', 'mean_area', 12,3,4,5)
  wbwindspeedarea <- loopccmlaglead(dat, 'wbwindspeed', 'mean_area', 12,3,4,5)
  
  
#Northing. e = 3, t = 2, er = 4
  actpnorthing <- loopccmlaglead(dat, 'actp', 'northing', 12,3,2,4)
  speednorthing <- loopccmlaglead(dat, 'speed', 'northing', 12,3,2,4)
  dirnorthing <- loopccmlaglead(dat, 'dir', 'northing', 12,3,2,4)
  aflownorthing <- loopccmlaglead(dat, 'aflow', 'northing', 12,3,2,4)
  mflownorthing <- loopccmlaglead(dat, 'mflow', 'northing', 12,3,2,4)
  mcdocnorthing <- loopccmlaglead(dat, 'mcdoc', 'northing', 12,3,2,4)
  acdocnorthing <- loopccmlaglead(dat, 'acdoc', 'northing', 12,3,2,4)
  amaxstagenorthing <- loopccmlaglead(dat, 'amaxstage', 'northing', 12,3,2,4)
  mmaxstagenorthing <- loopccmlaglead(dat, 'mmaxstage', 'northing', 12,3,2,4)
  rchlnorthing <- loopccmlaglead(dat, 'rchl', 'northing', 12,3,2,4)
  rTNnorthing <- loopccmlaglead(dat, 'rTN', 'northing', 12,3,2,4)
  marshmeanrainnorthing <- loopccmlaglead(dat, 'marshmeanrain', 'northing', 12,3,2,4)
  gsmeanstagenorthing <- loopccmlaglead(dat, 'gsmeanstage', 'northing', 12,3,2,4)
  areanorthing <- loopccmlaglead(dat, 'mean_area', 'northing', 12,3,2,4)
  mctnnorthing <- loopccmlaglead(dat, 'mctn', 'northing', 12,3,2,4)
  actnnorthing<- loopccmlaglead(dat, 'actn', 'northing', 12,3,2,4)
  gTPnorthing <- loopccmlaglead(dat, 'gTP', 'northing', 12,3,2,4)
  gTNnorthing <- loopccmlaglead(dat, 'gTN', 'northing', 12,3,2,4)
  rTPnorthing <- loopccmlaglead(dat, 'rTP', 'northing', 12,3,2,4)
  gTOCnorthing <- loopccmlaglead(dat, 'gTOC', 'northing', 12,3,2,4)
  rsalnorthing <- loopccmlaglead(dat, 'rsal', 'northing', 12,3,2,4)
  rTOCnorthing <- loopccmlaglead(dat, 'rTOC', 'northing', 12,3,2,4)
  wbwinddirnorthing <- loopccmlaglead(dat, 'wbwinddir', 'northing', 12,3,2,4)
  wbwindspeednorthing <- loopccmlaglead(dat, 'wbwindspeed', 'northing', 12,3,2,4)
  

  #Loops for rchl: e = 3, t = 3, er = 2
  actprchl <- loopccmlaglead(dat, 'actp', 'rchl', 12,3,3,2)
  speedrchl <- loopccmlaglead(dat, 'speed', 'rchl', 12,3,3,2)
  dirrchl <- loopccmlaglead(dat, 'dir', 'rchl', 12,3,3,2)
  aflowrchl <- loopccmlaglead(dat, 'aflow', 'rchl', 12,3,3,2)
  mflowrchl <- loopccmlaglead(dat, 'mflow', 'rchl', 12,3,3,2)
  mcdocrchl <- loopccmlaglead(dat, 'mcdoc', 'rchl', 12,3,3,2)
  acdocrchl <- loopccmlaglead(dat, 'acdoc', 'rchl', 12,3,3,2)
  amaxstagerchl <- loopccmlaglead(dat, 'amaxstage', 'rchl', 12,3,3,2)
  mmaxstagerchl <- loopccmlaglead(dat, 'mmaxstage', 'rchl', 12,3,3,2)
  northingrchl <- loopccmlaglead(dat, 'northing', 'rchl', 12,3,3,2)
  rTNrchl <- loopccmlaglead(dat, 'rTN', 'rchl', 12,3,3,2)
  marshmeanrainrchl <- loopccmlaglead(dat, 'marshmeanrain', 'rchl', 12,3,3,2)
  gsmeanstagerchl <- loopccmlaglead(dat, 'gsmeanstage', 'rchl', 12,3,3,2)
  arearchl <- loopccmlaglead(dat, 'mean_area', 'rchl', 12,3,3,2)
  mctnrchl <- loopccmlaglead(dat, 'mctn', 'rchl', 12,3,3,2)
  actnrchl<- loopccmlaglead(dat, 'actn', 'rchl', 12,3,3,2)
  gTPrchl <- loopccmlaglead(dat, 'gTP', 'rchl', 12,3,3,2)
  gTNrchl <- loopccmlaglead(dat, 'gTN', 'rchl', 12,3,3,2)
  rTPrchl <- loopccmlaglead(dat, 'rTP', 'rchl', 12,3,3,2)
  gchlrchl <- loopccmlaglead(dat, 'gchl', 'rchl', 12,3,3,2)
  gsalrchl <- loopccmlaglead(dat, 'gsal', 'rchl', 12,3,3,2)
  rsalrchl <- loopccmlaglead(dat, 'rsal', 'rchl', 12,3,3,2)
  gTOCrchl <- loopccmlaglead(dat, 'gTOC', 'rchl', 12,3,3,2)
  rTOCrchl <- loopccmlaglead(dat, 'rTOC', 'rchl', 12,3,3,2)
  rpHrchl <- loopccmlaglead(dat, 'rpH', 'rchl', 12,3,3,2)
  gpHrchl <- loopccmlaglead(dat, 'gpH', 'rchl', 12,3,3,2)
  gsrainfallrchl <- loopccmlaglead(dat, 'gsrainfall', 'rchl', 12,3,3,2)
  acnh4rchl <- loopccmlaglead(dat, 'acnh4', 'rchl', 12,3,3,2)
  gnh4rchl <- loopccmlaglead(dat, 'gNH4', 'rchl', 12,3,3,2)
  cnh4rchl <- loopccmlaglead(dat, 'cNH4', 'rchl', 12,3,3,2)
  cTOCrchl <- loopccmlaglead(dat, 'cTOC', 'rchl', 12,3,3,2)
  cDOrchl <- loopccmlaglead(dat, 'cDO', 'rchl', 12,3,3,2)
  cTPrchl <- loopccmlaglead(dat, 'cTP', 'rchl', 12,3,3,2)
  csalrchl <- loopccmlaglead(dat, 'csal', 'rchl', 12,3,3,2)
  cturbrchl <- loopccmlaglead(dat, 'cturb', 'rchl', 12,3,3,2)
  ctemprchl <- loopccmlaglead(dat, 'ctemp', 'rchl', 12,3,3,2)
  cTNrchl <- loopccmlaglead(dat, 'cTN', 'rchl', 12,3,3,2)
  cpHrchl <- loopccmlaglead(dat, 'cpH', 'rchl', 12,3,3,2)
  cchlrchl <- loopccmlaglead(dat, 'cchl', 'rchl', 12,3,3,2)
  enh4rchl <- loopccmlaglead(dat, 'eNH4', 'rchl', 12,3,3,2)
  eTOCrchl <- loopccmlaglead(dat, 'eTOC', 'rchl', 12,3,3,2)
  eDOrchl <- loopccmlaglead(dat, 'eDO', 'rchl', 12,3,3,2)
  eTPrchl <- loopccmlaglead(dat, 'eTP', 'rchl', 12,3,3,2)
  esalrchl <- loopccmlaglead(dat, 'esal', 'rchl', 12,3,3,2)
  eturbrchl <- loopccmlaglead(dat, 'eturb', 'rchl', 12,3,3,2)
  etemprchl <- loopccmlaglead(dat, 'etemp', 'rchl', 12,3,3,2)
  eTNrchl <- loopccmlaglead(dat, 'eTN', 'rchl', 12,3,3,2)
  epHrchl <- loopccmlaglead(dat, 'epH', 'rchl', 12,3,3,2)
  echlrchl <- loopccmlaglead(dat, 'echl', 'rchl', 12,3,3,2)
  dcbrrchl <- loopccmlaglead(dat, 'dcbr', 'rchl', 12,3,3,2)
  dcbrerchl <- loopccmlaglead(dat, 'dcbre', 'rchl', 12,3,3,2)
  jnh4rchl <- loopccmlaglead(dat, 'jNH4', 'rchl', 12,3,3,2)
  jTOCrchl <- loopccmlaglead(dat, 'jTOC', 'rchl', 12,3,3,2)
  jDOrchl <- loopccmlaglead(dat, 'jDO', 'rchl', 12,3,3,2)
  jTPrchl <- loopccmlaglead(dat, 'jTP', 'rchl', 12,3,3,2)
  jsalrchl <- loopccmlaglead(dat, 'jsal', 'rchl', 12,3,3,2)
  jturbrchl <- loopccmlaglead(dat, 'jturb', 'rchl', 12,3,3,2)
  jTNrchl <- loopccmlaglead(dat, 'jTN', 'rchl', 12,3,3,2)
  jpHrchl <- loopccmlaglead(dat, 'jpH', 'rchl', 12,3,3,2)
  jchlrchl <- loopccmlaglead(dat, 'jchl', 'rchl', 12,3,3,2)
  gtnloadrchl <- loopccmlaglead(dat, 'gtnload', 'rchl', 12,3,3,2)
  gtploadrchl <- loopccmlaglead(dat, 'gtpload', 'rchl', 12,3,3,2)
  gdocloadrchl <- loopccmlaglead(dat, 'gdocload', 'rchl', 12,3,3,2)
 
  #Loops for gchl: e = 4, t = 3, er = 4
  actpgchl <- loopccmlaglead(dat, 'actp', 'gchl', 12,4,3,4)
  speedgchl <- loopccmlaglead(dat, 'speed', 'gchl', 12,4,3,4)
  dirgchl <- loopccmlaglead(dat, 'dir', 'gchl', 12,4,3,4)
  aflowgchl <- loopccmlaglead(dat, 'aflow', 'gchl', 12,4,3,4)
  mflowgchl <- loopccmlaglead(dat, 'mflow', 'gchl', 12,4,3,4)
  mcdocgchl <- loopccmlaglead(dat, 'mcdoc', 'gchl', 12,4,3,4)
  acdocgchl <- loopccmlaglead(dat, 'acdoc', 'gchl', 12,4,3,4)
  amaxstagegchl <- loopccmlaglead(dat, 'amaxstage', 'gchl', 12,4,3,4)
  mmaxstagegchl <- loopccmlaglead(dat, 'mmaxstage', 'gchl', 12,4,3,4)
  northinggchl <- loopccmlaglead(dat, 'northing', 'gchl', 12,4,3,4)
  rTNgchl <- loopccmlaglead(dat, 'rTN', 'gchl', 12,4,3,4)
  marshmeanraingchl <- loopccmlaglead(dat, 'marshmeanrain', 'gchl', 12,4,3,4)
  gsmeanstagegchl <- loopccmlaglead(dat, 'gsmeanstage', 'gchl', 12,4,3,4)
  areagchl <- loopccmlaglead(dat, 'mean_area', 'gchl', 12,4,3,4)
  mctngchl <- loopccmlaglead(dat, 'mctn', 'gchl', 12,4,3,4)
  actngchl<- loopccmlaglead(dat, 'actn', 'gchl', 12,4,3,4)
  gTPgchl <- loopccmlaglead(dat, 'gTP', 'gchl', 12,4,3,4)
  gTNgchl <- loopccmlaglead(dat, 'gTN', 'gchl', 12,4,3,4)
  rTPgchl <- loopccmlaglead(dat, 'rTP', 'gchl', 12,4,3,4)
  rchlgchl <- loopccmlaglead(dat, 'rchl', 'gchl', 12,4,3,4)
  gsalgchl <- loopccmlaglead(dat, 'gsal', 'gchl', 12,4,3,4)
  rsalgchl <- loopccmlaglead(dat, 'rsal', 'gchl', 12,4,3,4)
  gTOCgchl <- loopccmlaglead(dat, 'gTOC', 'gchl', 12,4,3,4)
  rTOCgchl <- loopccmlaglead(dat, 'rTOC', 'gchl', 12,4,3,4)
  rpHgchl <- loopccmlaglead(dat, 'rpH', 'gchl', 12,4,3,4)
  gpHgchl <- loopccmlaglead(dat, 'gpH', 'gchl', 12,4,3,4)
  gsrainfallgchl <- loopccmlaglead(dat, 'gsrainfall', 'gchl', 12,4,3,4)
  acnh4gchl <- loopccmlaglead(dat, 'acnh4', 'gchl', 12,4,3,4)
  aflowcumgchl <- loopccmlaglead(dat, 'aflow_cum', 'gchl', 12,4,3,4)
  gnh4gchl <- loopccmlaglead(dat, 'gNH4', 'gchl', 12,4,3,4)
  cnh4gchl <- loopccmlaglead(dat, 'cNH4', 'gchl', 12,4,3,4)
  cTOCgchl <- loopccmlaglead(dat, 'cTOC', 'gchl', 12,4,3,4)
  cDOgchl <- loopccmlaglead(dat, 'cDO', 'gchl', 12,4,3,4)
  cTPgchl <- loopccmlaglead(dat, 'cTP', 'gchl', 12,4,3,4)
  csalgchl <- loopccmlaglead(dat, 'csal', 'gchl', 12,4,3,4)
  cturbgchl <- loopccmlaglead(dat, 'cturb', 'gchl', 12,4,3,4)
  ctempgchl <- loopccmlaglead(dat, 'ctemp', 'gchl', 12,4,3,4)
  cTNgchl <- loopccmlaglead(dat, 'cTN', 'gchl', 12,4,3,4)
  cpHgchl <- loopccmlaglead(dat, 'cpH', 'gchl', 12,4,3,4)
  cchlgchl <- loopccmlaglead(dat, 'cchl', 'gchl', 12,4,3,4)
  enh4gchl <- loopccmlaglead(dat, 'eNH4', 'gchl', 12,4,3,4)
  eTOCgchl <- loopccmlaglead(dat, 'eTOC', 'gchl', 12,4,3,4)
  eDOgchl <- loopccmlaglead(dat, 'eDO', 'gchl', 12,4,3,4)
  eTPgchl <- loopccmlaglead(dat, 'eTP', 'gchl', 12,4,3,4)
  esalgchl <- loopccmlaglead(dat, 'esal', 'gchl', 12,4,3,4)
  eturbgchl <- loopccmlaglead(dat, 'eturb', 'gchl', 12,4,3,4)
  etempgchl <- loopccmlaglead(dat, 'etemp', 'gchl', 12,4,3,4)
  eTNgchl <- loopccmlaglead(dat, 'eTN', 'gchl', 12,4,3,4)
  epHgchl <- loopccmlaglead(dat, 'epH', 'gchl', 12,4,3,4)
  echlgchl <- loopccmlaglead(dat, 'echl', 'gchl', 12,4,3,4)
  dcbrgchl <- loopccmlaglead(dat, 'dcbr', 'gchl', 12,4,3,4)
  dcbregchl <- loopccmlaglead(dat, 'dcbre', 'gchl', 12,4,3,4)
  
  #loops for jchl: e = 3, t = 4, er = 4
  cnh4jchl <- loopccmlaglead(dat, 'cNH4', 'jchl', 12,3,4,4)
  cTOCjchl <- loopccmlaglead(dat, 'cTOC', 'jchl', 12,3,4,4)
  cDOjchl <- loopccmlaglead(dat, 'cDO', 'jchl', 12,3,4,4)
  cTPjchl <- loopccmlaglead(dat, 'cTP', 'jchl', 12,3,4,4)
  csaljchl <- loopccmlaglead(dat, 'csal', 'jchl', 12,3,4,4)
  cturbjchl <- loopccmlaglead(dat, 'cturb', 'jchl', 12,3,4,4)
  ctempjchl <- loopccmlaglead(dat, 'ctemp', 'jchl', 12,3,4,4)
  cTNjchl <- loopccmlaglead(dat, 'cTN', 'jchl', 12,3,4,4)
  cpHjchl <- loopccmlaglead(dat, 'cpH', 'jchl', 12,3,4,4)
  cchljchl <- loopccmlaglead(dat, 'cchl', 'jchl', 12,3,4,4)
  enh4jchl <- loopccmlaglead(dat, 'eNH4', 'jchl', 12,3,4,4)
  eTOCjchl <- loopccmlaglead(dat, 'eTOC', 'jchl', 12,3,4,4)
  eDOjchl <- loopccmlaglead(dat, 'eDO', 'jchl', 12,3,4,4)
  eTPjchl <- loopccmlaglead(dat, 'eTP', 'jchl', 12,3,4,4)
  esaljchl <- loopccmlaglead(dat, 'esal', 'jchl', 12,3,4,4)
  eturbjchl <- loopccmlaglead(dat, 'eturb', 'jchl', 12,3,4,4)
  etempjchl <- loopccmlaglead(dat, 'etemp', 'jchl', 12,3,4,4)
  eTNjchl <- loopccmlaglead(dat, 'eTN', 'jchl', 12,3,4,4)
  epHjchl <- loopccmlaglead(dat, 'epH', 'jchl', 12,3,4,4)
  echljchl <- loopccmlaglead(dat, 'echl', 'jchl', 12,3,4,4)
  jnh4jchl <- loopccmlaglead(dat, 'jNH4', 'jchl', 12,3,4,4)
  jTOCjchl <- loopccmlaglead(dat, 'jTOC', 'jchl', 12,3,4,4)
  jDOjchl <- loopccmlaglead(dat, 'jDO', 'jchl', 12,3,4,4)
  jTPjchl <- loopccmlaglead(dat, 'jTP', 'jchl', 12,3,4,4)
  jsaljchl <- loopccmlaglead(dat, 'jsal', 'jchl', 12,3,4,4)
  jturbjchl <- loopccmlaglead(dat, 'jturb', 'jchl', 12,3,4,4)
  jTNjchl <- loopccmlaglead(dat, 'jTN', 'jchl', 12,3,4,4)
  jpHjchl <- loopccmlaglead(dat, 'jpH', 'jchl', 12,3,4,4)
  dcbrejchl <- loopccmlaglead(dat, 'dcbre', 'jchl', 12,3,4,4)
  rchljchl <- loopccmlaglead(dat, 'rchl', 'jchl', 12,3,4,4)
  
  #Garfield pH: e = 4 t = 3, er = 4
  actpgpH <- loopccmlaglead(dat, 'actp', 'gpH', 12,4,3,4)
  aflowgpH <- loopccmlaglead(dat, 'aflow', 'gpH', 12,4,3,4)
  mflowgpH <- loopccmlaglead(dat, 'mflow', 'gpH', 12,4,3,4)
  mcdocgpH <- loopccmlaglead(dat, 'mcdoc', 'gpH', 12,4,3,4)
  acdocgpH <- loopccmlaglead(dat, 'acdoc', 'gpH', 12,4,3,4)
  amaxstagegpH <- loopccmlaglead(dat, 'amaxstage', 'gpH', 12,4,3,4)
  mmaxstagegpH <- loopccmlaglead(dat, 'mmaxstage', 'gpH', 12,4,3,4)
  marshmeanraingpH <- loopccmlaglead(dat, 'marshmeanrain', 'gpH', 12,4,3,4)
  gsmeanstagegpH <- loopccmlaglead(dat, 'gsmeanstage', 'gpH', 12,4,3,4)
  actngpH<- loopccmlaglead(dat, 'actn', 'gpH', 12,4,3,4)
  gTPgpH <- loopccmlaglead(dat, 'gTP', 'gpH', 12,4,3,4)
  gTNgpH <- loopccmlaglead(dat, 'gTN', 'gpH', 12,4,3,4)
  rTPgpH <- loopccmlaglead(dat, 'rTP', 'gpH', 12,4,3,4)
  rchlgpH <- loopccmlaglead(dat, 'rchl', 'gpH', 12,4,3,4)
  gsalgpH <- loopccmlaglead(dat, 'gsal', 'gpH', 12,4,3,4)
  rsalgpH <- loopccmlaglead(dat, 'rsal', 'gpH', 12,4,3,4)
  gTOCgpH <- loopccmlaglead(dat, 'gTOC', 'gpH', 12,4,3,4)
  gsrainfallgpH <- loopccmlaglead(dat, 'gsrainfall', 'gpH', 12,4,3,4)
  acnh4gpH <- loopccmlaglead(dat, 'acnh4', 'gpH', 12,4,3,4)
  aflowcumgpH <- loopccmlaglead(dat, 'aflow_cum', 'gpH', 12,4,3,4)
  dcbrgpH <- loopccmlaglead(dat, 'dcbr', 'gpH', 12,4,3,4)
  dcbregpH <- loopccmlaglead(dat, 'dcbre', 'gpH', 12,4,3,4)
  gnh4gpH <- loopccmlaglead(dat, 'gNH4', 'gpH', 12,4,3,4)
  gchlgpH <- loopccmlaglead(dat, 'gchl', 'gpH', 12,4,3,4)
  
  #Garfield TP: e = 3 t = 6, er = 4 
  actpgTP <- loopccmlaglead(dat, 'actp', 'gTP', 12,3,6,4)
  aflowgTP <- loopccmlaglead_gtp(dat, 'aflow', 'gTP', 12,5,10,5)
  mflowgTP <- loopccmlaglead_gtp(dat, 'mflow', 'gTP', 12,5,10,5)
  mcdocgTP <- loopccmlaglead_gtp(dat, 'mcdoc', 'gTP', 12,5,10,5)
  acdocgTP <- loopccmlaglead_gtp(dat, 'acdoc', 'gTP', 12,5,10,5)
  amaxstagegTP <- loopccmlaglead_gtp(dat, 'amaxstage', 'gTP', 12,5,10,5)
  mmaxstagegTP <- loopccmlaglead_gtp(dat, 'mmaxstage', 'gTP', 12,5,10,5)
  marshmeanraingTP <- loopccmlaglead_gtp(dat, 'marshmeanrain', 'gTP', 12,5,10,5)
  gsmeanstagegTP <- loopccmlaglead_gtp(dat, 'gsmeanstage', 'gTP', 12,5,10,5)
  actngTP<- loopccmlaglead_gtp(dat, 'actn', 'gTP', 12,5,10,5)
  gpHgTP <- loopccmlaglead_gtp(dat, 'gTP', 'gTP', 12,5,10,5)
  gTNgTP <- loopccmlaglead_gtp(dat, 'gTN', 'gTP', 12,5,10,5)
  rTPgTP <- loopccmlaglead_gtp(dat, 'rTP', 'gTP', 12,5,10,5)
  rchlgTP <- loopccmlaglead_gtp(dat, 'rchl', 'gTP', 12,5,10,5)
  gsalgTP <- loopccmlaglead_gtp(dat, 'gsal', 'gTP', 12,5,10,5)
  rsalgTP <- loopccmlaglead_gtp(dat, 'rsal', 'gTP', 12,5,10,5)
  gTOCgTP <- loopccmlaglead_gtp(dat, 'gTOC', 'gTP', 12,5,10,5)
  gsrainfallgTP <- loopccmlaglead_gtp(dat, 'gsrainfall', 'gTP', 12,5,10,5)
  acnh4gTP <- loopccmlaglead_gtp(dat, 'acnh4', 'gTP', 12,5,10,5)
  aflowcumgTP <- loopccmlaglead_gtp(dat, 'aflow_cum', 'gTP', 12,5,10,5)
  dcbrgTP <- loopccmlaglead_gtp(dat, 'dcbr', 'gTP', 12,5,10,5)
  dcbregTP <- loopccmlaglead_gtp(dat, 'dcbre', 'gTP', 12,5,10,5)
  gnh4gTP <- loopccmlaglead_gtp(dat, 'gNH4', 'gTP', 12,5,10,5)
  gchlgTP <- loopccmlaglead_gtp(dat, 'gchl', 'gTP', 12,5,10,5)
  
  #Loops for gargrab: e = 2, t = 1, er = 3
  actpgargrabchl <- loopccmlaglead(dat, 'actp', 'gargrabchl', 12,2,1,3)
  aflowgargrabchl <- loopccmlaglead(dat, 'aflow', 'gargrabchl', 12,2,1,3)
  acdocgargrabchl <- loopccmlaglead(dat, 'acdoc', 'gargrabchl', 12,2,1,3)
  amaxstagegargrabchl <- loopccmlaglead(dat, 'amaxstage', 'gargrabchl', 12,2,1,3)
  rTNgargrabchl <- loopccmlaglead(dat, 'rTN', 'gargrabchl', 12,2,1,3)
  marshmeanraingargrabchl <- loopccmlaglead(dat, 'marshmeanrain', 'gargrabchl', 12,2,1,3)
  gsmeanstagegargrabchl <- loopccmlaglead(dat, 'gsmeanstage', 'gargrabchl', 12,2,1,3)
  actngargrabchl<- loopccmlaglead(dat, 'actn', 'gargrabchl', 12,2,1,3)
  gTPgargrabchl <- loopccmlaglead(dat, 'gTP', 'gargrabchl', 12,2,1,3)
  gTNgargrabchl <- loopccmlaglead(dat, 'gTN', 'gargrabchl', 12,2,1,3)
  rTPgargrabchl <- loopccmlaglead(dat, 'rTP', 'gargrabchl', 12,2,1,3)
  rchlgargrabchl <- loopccmlaglead(dat, 'rchl', 'gargrabchl', 12,2,1,3)
  gchlgargrabchl <- loopccmlaglead(dat, 'gchl', 'gargrabchl', 12,2,1,3)
  gsalgargrabchl <- loopccmlaglead(dat, 'gsal', 'gargrabchl', 12,2,1,3)
  rsalgargrabchl <- loopccmlaglead(dat, 'rsal', 'gargrabchl', 12,2,1,3)
  gTOCgargrabchl <- loopccmlaglead(dat, 'gTOC', 'gargrabchl', 12,2,1,3)
  rTOCgargrabchl <- loopccmlaglead(dat, 'rTOC', 'gargrabchl', 12,2,1,3)
  rpHgargrabchl <- loopccmlaglead(dat, 'rpH', 'gargrabchl', 12,2,1,3)
  gpHgargrabchl <- loopccmlaglead(dat, 'gpH', 'gargrabchl', 12,2,1,3)
  gsrainfallgargrabchl <- loopccmlaglead(dat, 'gsrainfall', 'gargrabchl', 12,2,1,3)
  acnh4gargrabchl <- loopccmlaglead(dat, 'acnh4', 'gargrabchl', 12,2,1,3)
  gnh4gargrabchl <- loopccmlaglead(dat, 'gNH4', 'gargrabchl', 12,2,1,3)
  dcbrgargrabchl <- loopccmlaglead(dat, 'dcbr', 'gargrabchl', 12,2,1,3)
  dcbregargrabchl <- loopccmlaglead(dat, 'dcbre', 'gargrabchl', 12,2,1,3)
  wbwinddirgargrabchl <- loopccmlaglead(dat, 'wbwinddir', 'gargrabchl', 12,2,1,3)
  wbwindspeedgargrabchl <- loopccmlaglead(dat, 'wbwindspeed', 'gargrabchl', 12,2,1,3)
  gtnloadgargrabchl <- loopccmlaglead(dat, 'gtnload', 'gargrabchl', 12,2,1,3)
  gtploadgargrabchl <- loopccmlaglead(dat, 'gtpload', 'gargrabchl', 12,2,1,3)
  gdocloadgargrabchl <- loopccmlaglead(dat, 'gdocload', 'gargrabchl', 12,2,1,3)
  chpstagegargrabchl <- loopccmlaglead(dat, 'chp_stage', 'gargrabchl', 12,2,1,3)
  ctocgargrabchl <- loopccmlaglead(dat, 'cTOC', 'gargrabchl', 12,2,1,3)
  aflowcumgargrabchl <- loopccmlaglead(dat, 'aflow_cum', 'gargrabchl', 12,2,1,3)
  ctpgargrabchl <- loopccmlaglead(dat, 'cTP', 'gargrabchl', 12,2,1,3)
  ctngargrabchl <- loopccmlaglead(dat, 'cTN', 'gargrabchl', 12,2,1,3)
  cphgargrabchl <- loopccmlaglead(dat, 'cpH', 'gargrabchl', 12,2,1,3)
  cturbgargrabchl <- loopccmlaglead(dat, 'cturb', 'gargrabchl', 12,2,1,3)
  
  #area_updated first. e = 3, t = 2, er = 4
  actparea <- loopccmlaglead(dat, 'actp', 'area_updated', 12,3,2,4)
  aflowarea <- loopccmlaglead(dat, 'aflow', 'area_updated', 12,3,2,4)
  acdocarea <- loopccmlaglead(dat, 'acdoc', 'area_updated', 12,3,2,4)
  amaxstagearea <- loopccmlaglead(dat, 'amaxstage', 'area_updated', 12,3,2,4)
  rchlarea <- loopccmlaglead(dat, 'rchl', 'area_updated', 12,3,2,4)
  rTNarea <- loopccmlaglead(dat, 'rTN', 'area_updated', 12,3,2,4)
  marshmeanrainarea <- loopccmlaglead(dat, 'marshmeanrain', 'area_updated', 12,3,2,4)
  gsmeanstagearea <- loopccmlaglead(dat, 'gsmeanstage', 'area_updated', 12,3,2,4)
  actnarea <- loopccmlaglead(dat, 'actn', 'area_updated', 12,3,2,4)
  gTParea <- loopccmlaglead(dat, 'gTP', 'area_updated', 12,3,2,4)
  gTNarea <- loopccmlaglead(dat, 'gTN', 'area_updated', 12,3,2,4)
  rTParea <- loopccmlaglead(dat, 'rTP', 'area_updated', 12,3,2,4)
  gchlarea <- loopccmlaglead(dat, 'gchl', 'area_updated', 12,3,2,4)
  gsalarea <- loopccmlaglead(dat, 'gsal', 'area_updated', 12,3,2,4)
  rsalarea <- loopccmlaglead(dat, 'rsal', 'area_updated', 12,3,2,4)
  gTOCarea <- loopccmlaglead(dat, 'gTOC', 'area_updated', 12,3,2,4)
  rTOCarea <- loopccmlaglead(dat, 'rTOC', 'area_updated', 12,3,2,4)
  rpHarea <- loopccmlaglead(dat, 'rpH', 'area_updated', 12,3,2,4)
  gpHarea <- loopccmlaglead(dat, 'gpH', 'area_updated', 12,3,2,4)
  gsrainfallarea <- loopccmlaglead(dat, 'gsrainfall', 'area_updated', 12,3,2,4)
  acnh4area <- loopccmlaglead(dat, 'acnh4', 'area_updated', 12,3,2,4)
  aflowcumarea <- loopccmlaglead(dat, 'aflow_cum', 'area_updated', 12,3,2,4)
  gnh4area <- loopccmlaglead(dat, 'gNH4', 'area_updated', 12,3,2,4)
  dcbrarea <- loopccmlaglead(dat, 'dcbr', 'area_updated', 12,3,2,4)
  dcbrearea <- loopccmlaglead(dat, 'dcbre', 'area_updated', 12,3,2,4)
  wbwinddirarea <- loopccmlaglead(dat, 'wbwinddir', 'area_updated', 12,3,2,4)
  wbwindspeedarea <- loopccmlaglead(dat, 'wbwindspeed', 'area_updated', 12,3,2,4)
  gtnloadarea <- loopccmlaglead(dat, 'gtnload', 'area_updated', 12,3,2,4)
  gtploadarea <- loopccmlaglead(dat, 'gtpload', 'area_updated', 12,3,2,4)
  gdocloadarea <- loopccmlaglead(dat, 'gdocload', 'area_updated', 12,3,2,4)
  chpstagearea <- loopccmlaglead(dat, 'chp_stage', 'area_updated', 12,3,2,4)
  ctocarea <- loopccmlaglead(dat, 'cTOC', 'area_updated', 12,3,2,4)
  ctparea <- loopccmlaglead(dat, 'cTP', 'area_updated', 12,3,2,4)
  ctnarea <- loopccmlaglead(dat, 'cTN', 'area_updated', 12,3,2,4)
  cpharea <- loopccmlaglead(dat, 'cpH', 'area_updated', 12,3,2,4)
  cturbarea <- loopccmlaglead(dat, 'cturb', 'area_updated', 12,3,2,4)
  
  graphlag <- function(x){
  x1 <- x %>% slice(2:n())
  
  ggplot(x1, aes(x = lag, y = pred)) +
    geom_point(color = "blue", size = 2) +  # Points for pred
    geom_errorbar(aes(ymin = pred - sdpred, ymax = pred + sdpred), width = 0.2, color = "darkgray") +  # SD bars
    geom_line(color = "black", linewidth = 1) +  # Connecting curve
    geom_hline(aes(yintercept = 0))+
    scale_x_continuous(breaks = seq(min(gTPgchl$lag), max(gTPgchl$lag), by = 2))+
    labs(
      x = "Lag (1 month)",
      y = "Prediction skill"
    ) +
    theme(
      axis.title = element_text(face = "bold")
    )+
    theme_classic()}
  
  graphlag(speedarea)
  
  ggsave(filename = "E:/FIU/PostDoc/FB_sediment_algal_blooms/Project/Data/Figures_EDM/area_speed_lag.png")
  
##Surrogate tests for seasonality on calculated effects



##Laglead rho values for seasonality
rho_lagleadfun_parallel <- function(dat, x, y, E, tau, er, NSURR, z){
  df1 <- dat %>%
    dplyr::select(!!sym(x), !!sym(y)) %>%
    dplyr::rename(xvar = !!sym(x), yvar = !!sym(y))  # consistent column names for lag and ccm
  
  df1[, c("xvar", "yvar")] <- scale(df1[, c("xvar", "yvar")])
  
  df_pval <- data.frame('laglead' = NA, 'p_value' = NA)
  
  
  for(j in 0:z){
    df_sur <- data.frame('pred' = NA)
    df2 <- df1 %>%
      mutate(ll = lag(xvar, j)) %>%
      dplyr::select(yvar, ll) %>%
      drop_na()
  surdat <-  as.data.frame(rEDM::SurrogateData(df2[,1], method = 'seasonal', T_period = 12, num_surr = NSURR))
  surdat1 <- as.data.frame(cbind(as.data.frame(df2[,2]), surdat))
  colnames(surdat1)[1] <- 'cause'
  libsize_str <- paste("6", nrow(df2)-12, "6")
  idx_cols <- 2:ncol(surdat1)                         # columns 2..n are libraries
  target_col <- colnames(surdat1)[1]                  # e.g., "cause"
  
  rho_surr <- future.apply::future_sapply(
    idx_cols,
    FUN = function(i_col) {
      lib_col <- colnames(surdat1)[i_col]
      
      ccm_s <- rEDM::CCM(
        dataFrame       = surdat1,
        E               = E,
        tau             = -tau,
        exclusionRadius = er,
        target          = colnames(surdat1)[1],                    
        columns         = lib_col,        
        libSizes        = libsize_str,                   
        sample          = 100,
        random          = TRUE,
        noTime          = TRUE,
        includeData     = TRUE,
        parameterList   = TRUE
      )
      
      return(ccm_s$LibMeans[nrow(ccm_s$LibMeans),2])
    }        # independent RNG per worker (reproducible)
    # you can also set: future.scheduling = 1 to split work evenly across workers
  )
  

   ccm_real <- CCM( dataFrame = df2,
                   E = E,   # embedding dimension
                   tau = -tau,   # embedding delay
                   exclusionRadius = er,   # Theiler window
                   target = colnames(df2)[2],   # prediction target (cause)
                   columns = colnames(df2)[1],   # library (effect) 
                   libSizes = libsize_str,  # string for sequence 'from, to, by'
                   sample = 100,   # number of replicate tests at each libSize
                   parameterList = TRUE,
                   includeData = TRUE,
                   noTime = TRUE
  )
  
  true_rho <- ccm_real$LibMeans[nrow(ccm_real$LibMeans),2]
  # Compute p-value
  k <- which(rho_surr >= true_rho ) %>% length()  # number of surrogate rho values exceeding the library's rho
  dp <- data.frame('laglead' = -j, 'p_value' = (k+1)/(NSURR+1))  # p-value: (k+1)/(n+1) where k is number of 'successes' and NSURR is total number of surrogates
  df_pval <- rbind(df_pval, dp)
  } 
  
  for(j in 0:z){
    df_sur <- data.frame('pred' = NA)
    df2 <- df1 %>%
      mutate(ll = lead(xvar, j)) %>%
      dplyr::select(yvar, ll) %>%
      drop_na()
    surdat <-  as.data.frame(rEDM::SurrogateData(df2[,1], method = 'seasonal', T_period = 12, num_surr = NSURR))
    surdat1 <- as.data.frame(cbind(as.data.frame(df2[,2]), surdat))
    colnames(surdat1)[1] <- 'cause'
    libsize_str <- paste("6", nrow(df2)-12, "6")
    idx_cols <- 2:ncol(surdat1)                         # columns 2..n are libraries
    target_col <- colnames(surdat1)[1]                  # e.g., "cause"
    
    rho_surr <- future.apply::future_sapply(
      idx_cols,
      FUN = function(i_col) {
        lib_col <- colnames(surdat1)[i_col]
        
        ccm_s <- rEDM::CCM(
          dataFrame       = surdat1,
          E               = E,
          tau             = -tau,
          exclusionRadius = er,
          target          = colnames(surdat1)[1],                    
          columns         = lib_col,        
          libSizes        = libsize_str,                   
          sample          = 100,
          random          = TRUE,
          noTime          = TRUE,
          includeData     = TRUE,
          parameterList   = TRUE
        )
        
        return(ccm_s$LibMeans[nrow(ccm_s$LibMeans),2])
      }        # independent RNG per worker (reproducible)
      # you can also set: future.scheduling = 1 to split work evenly across workers
    )
    
    ccm_real <- CCM( dataFrame = df2,
                     E = E,   # embedding dimension
                     tau = -tau,   # embedding delay
                     exclusionRadius = er,   # Theiler window
                     target = colnames(df2)[2],   # prediction target (cause)
                     columns = colnames(df2)[1],   # library (effect) 
                     libSizes = libsize_str,  # string for sequence 'from, to, by'
                     sample = 100,   # number of replicate tests at each libSize
                     parameterList = TRUE,
                     includeData = TRUE,
                     noTime = TRUE
    )
    true_rho <- ccm_real$LibMeans[nrow(ccm_real$LibMeans),2]
    # Compute p-value
    k <- which(rho_surr >= true_rho ) %>% length()  # number of surrogate rho values exceeding the library's rho
    dp <- data.frame('laglead' = j, 'p_value' = (k+1)/(NSURR+1))  # p-value: (k+1)/(n+1) where k is number of 'successes' and NSURR is total number of surrogates
    df_pval <- rbind(df_pval, dp)
 
  } 
  df_pval <- df_pval %>% distinct(laglead, .keep_all = T) %>% drop_na()
  return(df_pval) }

#Run these in parallel!!! Got it working! Let's start with 100 surrogates for all of the significant ccms
future::plan(multisession, workers = max(1, parallel::detectCores() - 1))
future::plan(sequential)
#rchl
rhorchlrTN <- rho_lagleadfun_parallel(dat, 'rTN', 'rchl', 3,3,2,100,12)
rhorchlrTOC <- rho_lagleadfun_parallel(dat, 'rTOC', 'rchl', 3,3,2,100,12)
rhorchlrTP <- rho_lagleadfun_parallel(dat, 'rTP', 'rchl', 3,3,2,100,12)
rhorchlgchl <- rho_lagleadfun_parallel(dat, 'gchl', 'rchl', 3,3,2,100,12)
rhorchlgTN <- rho_lagleadfun_parallel(dat, 'gTN', 'rchl', 3,3,2,100,12)
rhorchlgTOC <- rho_lagleadfun_parallel(dat, 'gTOC', 'rchl', 3,3,2,100,12)
rhorchlgTP <- rho_lagleadfun_parallel(dat, 'gTP', 'rchl', 3,3,2,100,12)
rhorchlgsal <- rho_lagleadfun_parallel(dat, 'gsal', 'rchl', 3,3,2,100,12)
rhorchlarea <- rho_lagleadfun_parallel(dat, 'mean_area', 'rchl', 3,3,2,100,12)
rhorchlgchl <- rho_lagleadfun_parallel(dat, 'gchl', 'rchl', 3,3,2,100,12)
rhorchlgNH4 <- rho_lagleadfun_parallel(dat, 'gNH4', 'rchl', 3,3,2,100,12)
rhorchlcNH4 <- rho_lagleadfun_parallel(dat, 'cNH4', 'rchl', 3,3,2,100,12)
rhorchlcTP <- rho_lagleadfun_parallel(dat, 'cTP', 'rchl', 3,3,2,100,12)
rhorchlcturb <- rho_lagleadfun_parallel(dat, 'cturb', 'rchl', 3,3,2,100,12)
rhorchlcchl <- rho_lagleadfun_parallel(dat, 'cchl', 'rchl', 3,3,2,100,12)
rhorchleNH4 <- rho_lagleadfun_parallel(dat, 'eNH4', 'rchl', 3,3,2,100,12)
rhorchleTP <- rho_lagleadfun_parallel(dat, 'eTP', 'rchl', 3,3,2,100,12)
rhorchleturb <- rho_lagleadfun_parallel(dat, 'eturb', 'rchl', 3,3,2,100,12)
rhorchleTN <- rho_lagleadfun_parallel(dat, 'eTN', 'rchl', 3,3,2,100,12)
rhorchldcbr <- rho_lagleadfun_parallel(dat, 'dcbr', 'rchl', 3,3,2,100,12)
rhorchldcbre <- rho_lagleadfun_parallel(dat, 'dcbre', 'rchl', 3,3,2,100,12)
#gchl
rhogchlaflow <- rho_lagleadfun_parallel(dat, 'aflow', 'gchl', 4,3,4,100,12)
rhogchlarea <- rho_lagleadfun_parallel(dat, 'mean_area', 'gchl', 4,3,4,100,12)
rhogchlgpH <- rho_lagleadfun_parallel(dat, 'gpH', 'gchl', 4,3,4,100,12)
rhogchlgsal <- rho_lagleadfun_parallel(dat, 'gsal', 'gchl', 4,3,4,100,12)
rhogchlgTN <- rho_lagleadfun_parallel(dat, 'gTN', 'gchl', 4,3,4,100,12)
rhogchlgTOC <- rho_lagleadfun_parallel(dat, 'gTOC', 'gchl', 4,3,4,100,12)
rhogchlgTP <- rho_lagleadfun_parallel(dat, 'gTP', 'gchl', 4,3,4,100,12)
rhogchlmctn <- rho_lagleadfun_parallel(dat, 'mctn', 'gchl', 4,3,4,100,12)
rhogchlnorthing <- rho_lagleadfun_parallel(dat, 'northing', 'gchl', 4,3,4,100,12)
rhogchlrsal <- rho_lagleadfun_parallel(dat, 'rsal', 'gchl', 4,3,4,100,12)
rhogchlrchl <- rho_lagleadfun_parallel(dat, 'rchl', 'gchl', 4,3,4,100,12)
rhogchlgNH4 <- rho_lagleadfun_parallel(dat, 'gNH4', 'gchl', 4,3,4,100,12)
#northing
rhonorthinggTOC <- rho_lagleadfun_parallel(dat, 'gTOC', 'northing', 3,2,4,100,12)
rhonorthinggTP <- rho_lagleadfun_parallel(dat, 'gTP', 'northing', 3,2,4,100,12)
rhonorthinggTN <- rho_lagleadfun_parallel(dat, 'gTN', 'northing', 3,2,4,100,12)
rhonorthingacdoc <- rho_lagleadfun_parallel(dat, 'acdoc', 'northing', 3,2,4,100,12)
rhonorthingactn <- rho_lagleadfun_parallel(dat, 'actn', 'northing', 3,2,4,100,12)
rhonorthingrsal <- rho_lagleadfun_parallel(dat, 'rsal', 'northing', 3,2,4,100,12)
#area
rhoareaaflow <- rho_lagleadfun_parallel(dat, 'aflow', 'mean_area', 3,4,5,100,12)
rhoareaamaxstage <- rho_lagleadfun_parallel(dat, 'amaxstage', 'mean_area', 3,4,5,100,12)
rhoareagsmeanstage <- rho_lagleadfun_parallel(dat, 'gsmeanstage', 'mean_area', 3,4,5,100,12)
rhoarearchl <- rho_lagleadfun_parallel(dat, 'rchl', 'mean_area', 3,4,5,100,12)
rhoarearTN <- rho_lagleadfun_parallel(dat, 'rTN', 'mean_area', 3,4,5,100,12)
rhoareaacdoc <- rho_lagleadfun_parallel(dat, 'acdoc', 'mean_area', 3,4,5,100,12)
rhoareadir <- rho_lagleadfun_parallel(dat, 'dir', 'mean_area', 3,4,5,100,12)
rhoareagpH <- rho_lagleadfun_parallel(dat, 'gpH', 'mean_area', 3,4,5,100,12)
rhoareagTOC <- rho_lagleadfun_parallel(dat, 'gTOC', 'mean_area', 3,4,5,100,12)
rhoareamarshmeanrain <- rho_lagleadfun_parallel(dat, 'marshmeanrain', 'mean_area', 3,4,5,100,12)
rhoareamcdoc <- rho_lagleadfun_parallel(dat, 'mcdoc', 'mean_area', 3,4,5,100,12)
rhoareamflow <- rho_lagleadfun_parallel(dat, 'mflow', 'mean_area', 3,4,5,100,12)
rhoareammaxstage <- rho_lagleadfun_parallel(dat, 'mmaxstage', 'mean_area', 3,4,5,100,12)
rhoarearTOC <- rho_lagleadfun_parallel(dat, 'rTOC', 'mean_area', 3,4,5,100,12)
rhoarearTP <- rho_lagleadfun_parallel(dat, 'rTP', 'mean_area', 3,4,5,100,12)
rhoareaspeed <- rho_lagleadfun_parallel(dat, 'speed', 'mean_area', 3,4,5,100,12)
rhoarearpH <- rho_lagleadfun_parallel(dat, 'rpH', 'mean_area', 3,4,5,100,12)
rhoareacTOC <- rho_lagleadfun_parallel(dat, 'cTOC', 'mean_area', 3,4,5,100,12)
rhoareacDO <- rho_lagleadfun_parallel(dat, 'cDO', 'mean_area', 3,4,5,100,12)
rhoareacTP <- rho_lagleadfun_parallel(dat, 'cTP', 'mean_area', 3,4,5,100,12)
rhoareacTN <- rho_lagleadfun_parallel(dat, 'cTN', 'mean_area', 3,4,5,100,12)
rhoareacchl <- rho_lagleadfun_parallel(dat, 'cchl', 'mean_area', 3,4,5,100,12)
rhoareaflowcum <- rho_lagleadfun_parallel(dat, 'aflow_cum', 'mean_area', 3,4,5,100,12)
rhoareaeTOC <- rho_lagleadfun_parallel(dat, 'eTOC', 'mean_area', 3,4,5,100,12)
rhoareadcbr <- rho_lagleadfun_parallel(dat, 'dcbr', 'mean_area', 3,4,5,100,12)
rhoareadcbre <- rho_lagleadfun_parallel(dat, 'dcbre', 'mean_area', 3,4,5,100,12)

#jchl
rhojchlcDO <- rho_lagleadfun_parallel(dat, 'cDO', 'jchl', 3,4,4,100,12)
rhojchlcsal <- rho_lagleadfun_parallel(dat, 'csal', 'jchl', 3,4,4,100,12)
rhojchlcturb <- rho_lagleadfun_parallel(dat, 'cturb', 'jchl', 3,4,4,100,12)
rhojchlctemp <- rho_lagleadfun_parallel(dat, 'ctemp', 'jchl', 3,4,4,100,12)
rhojchleTOC <- rho_lagleadfun_parallel(dat, 'eTOC', 'jchl', 3,4,4,100,12)
rhojchlesal <- rho_lagleadfun_parallel(dat, 'esal', 'jchl', 3,4,4,100,12)
rhojchletemp <- rho_lagleadfun_parallel(dat, 'etemp', 'jchl', 3,4,4,100,12)
rhojchleTN <- rho_lagleadfun_parallel(dat, 'eTN', 'jchl', 3,4,4,100,12)
rhojchlechl <- rho_lagleadfun_parallel(dat, 'echl', 'jchl', 3,4,4,100,12)
rhojchljsal <- rho_lagleadfun_parallel(dat, 'jsal', 'jchl', 3,4,4,100,12)
rhojchljturb <- rho_lagleadfun_parallel(dat, 'jturb', 'jchl', 3,4,4,100,12)

#gpH
rhogpHactp <- rho_lagleadfun_parallel(dat, 'actn', 'gpH', 4,3,4,100,12)
rhogpHamaxstage <- rho_lagleadfun_parallel(dat, 'amaxstage', 'gpH', 4,3,4,100,12)
rhogpHaflowcum <- rho_lagleadfun_parallel(dat, 'aflow_cum', 'gpH', 4,3,4,100,12)
rhogpHgnh4 <- rho_lagleadfun_parallel(dat, 'gNH4', 'gpH', 4,3,4,100,12)

#gargrab
rhogargrabaflow <- rho_lagleadfun_parallel(dat, 'aflow', 'gargrabchl', 2,1,3,100,12)
rhogargrabamaxstage <- rho_lagleadfun_parallel(dat, 'amaxstage', 'gargrabchl', 2,1,3,100,12)
rhogargrabgsrainfall <- rho_lagleadfun_parallel(dat, 'gsrainfall', 'gargrabchl', 2,1,3,100,12)
rhogargrabmarshmeanrain <- rho_lagleadfun_parallel(dat, 'marshmeanrain', 'gargrabchl', 2,1,3,100,12)
rhogargrabrTOC <- rho_lagleadfun_parallel(dat, 'rTOC', 'gargrabchl', 2,1,3,100,12)
rhogargrabrsal <- rho_lagleadfun_parallel(dat, 'rsal', 'gargrabchl', 2,1,3,100,12)
rhogargrabgtpload <- rho_lagleadfun_parallel(dat, 'gtpload', 'gargrabchl', 2,1,3,100,12)
rhogargrabgdocload <- rho_lagleadfun_parallel(dat, 'gdocload', 'gargrabchl', 2,1,3,100,12)
rhogargrabcph <- rho_lagleadfun_parallel(dat, 'cpH', 'gargrabchl', 2,1,3,100,12)

#area_updated
rhoareaacdoc <- rho_lagleadfun_parallel(dat, 'acdoc', 'area_updated', 3,2,4,100,12)
rhoarearTP <- rho_lagleadfun_parallel(dat, 'rTP', 'area_updated', 3,2,4,100,12)
rhoareagsrainfall <- rho_lagleadfun_parallel(dat, 'gsrainfall', 'area_updated', 3,2,4,100,12)
rhoareagtnload <- rho_lagleadfun_parallel(dat, 'gtnload', 'area_updated', 3,2,4,100,12)
rhoareadcbre <- rho_lagleadfun_parallel(dat, 'dcbre', 'area_updated', 3,2,4,100,12)
rhoareagdocload <- rho_lagleadfun_parallel(dat, 'gdocload', 'area_updated', 3,2,4,100,12)
rhoareaaflow <- rho_lagleadfun_parallel(dat, 'aflow', 'area_updated', 3,2,4,100,12)

future::plan(sequential)

names(dat)


# x: data with cols laglead, pred, sdpred
# p_df: data with cols laglead and p (p-values)
graphlag <- function(x, p_df = NULL) {
  #Title from the symbol name used for `x`
  plot_title <- deparse(substitute(x))
  
  #Merge in p-values and make significance labels (if provided)
  dat <- x
  if (!is.null(p_df)) {
    dat <- dat %>%
      left_join(p_df, by = "laglead") %>%
      mutate(sig_lbl = case_when(
        !is.na(p_value) & p_value <= 0.05  ~ "*",
        TRUE                   ~ ""
      ))
  } else {
    dat <- dat %>% mutate(sig_lbl = "")
  }
  dat <- dat %>% filter(laglead <= 2)
  # vertical offset so the asterisks clear the error bars
  y_pad <- diff(range(dat$pred, na.rm = TRUE)) * 0.04
  dat <- dat %>% mutate(y_aster = pred + sdpred + y_pad)
  
  ggplot(dat, aes(x = laglead, y = pred)) +
    geom_point(color = "blue", size = 1.5) +
    geom_errorbar(aes(ymin = pred - sdpred, ymax = pred + sdpred),
                  width = 0.5, color = "darkgray") +
    geom_line(color = "black", linewidth = 1) +
    geom_hline(yintercept = 0) +
    # asterisks (only where non-empty)
    geom_text(aes(y = y_aster, label = sig_lbl),
              vjust = -0.2, size = 4, na.rm = TRUE) +
    scale_x_continuous(breaks = seq(-12, 12, by = 2)) +
    labs(
      title = plot_title,
      x = "Lag (1 month)",
      y = "Prediction skill"
    ) +
    coord_cartesian(clip = "off") + # avoid clipping asterisks at top
    theme_classic() +
    theme(
      axis.title = element_text(face = "bold"),
      plot.margin = margin(10, 20, 10, 10)
    )
}

gacdocarea <- graphlag(acdocarea, rhoareaacdoc) #yes
gacdocarea
ggtocarea <- graphlag(gTOCarea, rhoareagTOC) #yes
ggtocarea
gmcdocarea <- graphlag(mcdocarea, rhoareamcdoc) #yes
gmcdocarea
gmmaxstagearea <- graphlag(mmaxstagearea, rhoareammaxstage) #yes
gmmaxstagearea
gamaxstagearea <- graphlag(amaxstagearea, rhoareaamaxstage) #yes
gamaxstagearea
ggsmeanstagearea <- graphlag(gsmeanstagearea, rhoareagsmeanstage) #yesish
ggsmeanstagearea
grchlarea <- graphlag(rchlarea, rhoarearchl) #yes
grchlarea
grtnarea <- graphlag(rTNarea, rhoarearTN) #yes
grtnarea
grtocarea <- graphlag(rTOCarea, rhoarearTOC) #yes
grtocarea
grtparea <- graphlag(rTParea, rhoarearTP) #yes
grtparea
gareagchl <- graphlag(areagchl, rhogchlarea) #yes
gareagchl
ggphgchl <- graphlag(gpHgchl, rhogchlgpH) #yes
ggphgchl
ggsalgchl <- graphlag(gsalgchl, rhogchlgsal) #ish
ggsalgchl
ggtngchl <- graphlag(gTNgchl, rhogchlgTN) #yes
ggtngchl
ggtocgchl <- graphlag(gTOCgchl, rhogchlgTOC) #yes
ggtocgchl
ggtpgchl <- graphlag(gTPgchl, rhogchlgTP) #yes
ggtpgchl
grsalgchl <- graphlag(rsalgchl, rhogchlrsal) #no
grsalgchl
gacdocnorthing <- graphlag(acdocnorthing, rhonorthingacdoc) #yes
gacdocnorthing
gactnnorthing <- graphlag(actnnorthing, rhonorthingactn) #no
gactnnorthing
grsalnorthing <- graphlag(rsalnorthing, rhonorthingrsal) #yes
grsalnorthing
garearchl <- graphlag(arearchl, rhorchlarea) #yes
garearchl
ggsalrchl <- graphlag(gsalrchl, rhorchlgsal) #no
ggsalrchl
ggtnrchl <- graphlag(gTNrchl, rhorchlgTN) #yes
ggtnrchl
ggtocrchl <- graphlag(gTOCrchl, rhorchlgTOC) #yes
ggtocrchl
ggtprchl <- graphlag(gTPrchl, rhorchlgTP) #yes
ggtprchl
ggchlrchl <- graphlag(gchlrchl, rhorchlgchl) #yes
ggchlrchl
grtnrchl <- graphlag(rTNrchl, rhorchlrTN) #yes
grtnrchl
grtocrchl <- graphlag(rTOCrchl, rhorchlrTOC) #yes
grtocrchl
grtprchl <- graphlag(rTPrchl, rhorchlrTP) #yes
grtprchl
gctocarea <- graphlag(cTOCarea, rhoareacTOC)
gctocarea
gcdoarea <- graphlag(cDOarea, rhoareacDO)
gcdoarea
gctparea <- graphlag(cTParea, rhoareacTP)
gctparea
gctnarea <- graphlag(cTNarea, rhoareacTN)
gctnarea
gcchlarea <- graphlag(cchlarea, rhoareacchl)
gcchlarea
ggnh4rchl <- graphlag(gnh4rchl, rhorchlgNH4)
ggnh4rchl
gcnh4rchl <- graphlag(cnh4rchl, rhorchlcNH4)
gcnh4rchl
gctprchl <- graphlag(cTPrchl, rhorchlcTP)
gctprchl
gcturbrchl <- graphlag(cturbrchl, rhorchlcturb)
gcturbrchl
gcchlrchl <- graphlag(cchlrchl, rhorchlcchl)
gcchlrchl
getocarea <- graphlag(eTOCarea, rhoareaeTOC)
getocarea
getprchl <- graphlag(eTPrchl, rhorchleTP)
getprchl
geturbrchl <- graphlag(eturbrchl, rhorchleturb)
geturbrchl
getnrchl <- graphlag(eTNrchl, rhorchleTN)
getnrchl
gdcbrearea <- graphlag(dcbrearea, rhoareadcbre)
gdcbrearea
gdcbrerchl <- graphlag(dcbrerchl, rhorchldcbre)
gdcbrerchl
gcDOjchl <- graphlag(cDOjchl, rhojchlcDO)
gcDOjchl
gaflowgargrab <- graphlag(aflowgargrabchl, rhogargrabaflow)
gaflowgargrab
gamaxstagegargrab <- graphlag(amaxstagegargrabchl, rhogargrabamaxstage)
gamaxstagegargrab
ggsrainfallgargrab <- graphlag(gsrainfallgargrabchl, rhogargrabgsrainfall)
ggsrainfallgargrab
grTOCgargrab <- graphlag(rTOCgargrabchl, rhogargrabrTOC)
grTOCgargrab
grsalgargrab <- graphlag(rsalgargrabchl, rhogargrabrsal)
grsalgargrab
ggtploadgargrab <- graphlag(gtploadgargrabchl, rhogargrabgtpload)
ggtploadgargrab
ggdocloadgargrab <- graphlag(gdocloadgargrabchl, rhogargrabgdocload)
ggdocloadgargrab
gcphgargrab <- graphlag(cphgargrabchl, rhogargrabcph)
gcphgargrab
gacdocarea1 <- graphlag(acdocarea, rhoareaacdoc)
gacdocarea1
grTParea <- graphlag(rTParea, rhoarearTP)
grTParea
ggsrainfallarea <- graphlag(gsrainfallarea, rhoareagsrainfall)
ggsrainfallarea
gdcbrearea <- graphlag(dcbrearea, rhoareadcbre)
gdcbrearea
ggtnloadarea <- graphlag(gtnloadarea, rhoareagtnload)
ggtnloadarea
ggdocloadarea <- graphlag(gdocloadarea, rhoareagdocload)
ggdocloadarea
gaflowarea <- graphlag(aflowarea, rhoareaaflow)
gaflowarea


ggsave(filename = 'plots/gtocarea_lag.png', plot = ggtocarea)
ggsave(filename = 'plots/mcdocarea_lag.png', plot = gmcdocarea)
ggsave(filename = 'plots/mmaxstagearea_lag.png', plot = gmmaxstagearea)
ggsave(filename = 'plots/amaxstagearea_lag.png', plot = gamaxstagearea)
ggsave(filename = 'plots/gsmeanstagearea_lag.png', plot = ggsmeanstagearea)
ggsave(filename = 'plots/rchlarea_lag.png', plot = grchlarea)
ggsave(filename = 'plots/rtnarea_lag.png', plot = grtnarea)
ggsave(filename = 'plots/rtocarea_lag.png', plot = grtocarea)
ggsave(filename = 'plots/rtparea_lag.png', plot = grtparea)
ggsave(filename = 'plots/areagchl_lag.png', plot = gareagchl)
ggsave(filename = 'plots/gphgchl_lag.png', plot = ggphgchl)
ggsave(filename = 'plots/gsalgchl_lag.png', plot = ggsalgchl)
ggsave(filename = 'plots/gtngchl_lag.png', plot = ggtngchl)
ggsave(filename = 'plots/gtocgchl_lag.png', plot = ggtocgchl)
ggsave(filename = 'plots/gtpgchl_lag.png', plot = ggtpgchl)
ggsave(filename = 'plots/rsalgchl_lag.png', plot = grsalgchl)
ggsave(filename = 'plots/acdocnorthing_lag.png', plot = gacdocnorthing)
ggsave(filename = 'plots/actnnorthing_lag.png', plot = gactnnorthing)
ggsave(filename = 'plots/rsalnorthing_lag.png', plot = grsalnorthing)
ggsave(filename = 'plots/arearchl_lag.png', plot = garearchl)
ggsave(filename = 'plots/gsalrchl_lag.png', plot = ggsalrchl)
ggsave(filename = 'plots/gtnrchl_lag.png', plot = ggtnrchl)
ggsave(filename = 'plots/gtocrchl_lag.png', plot = ggtocrchl)
ggsave(filename = 'plots/gtprchl_lag.png', plot = ggtprchl)
ggsave(filename = 'plots/gchlrchl_lag.png', plot = ggchlrchl)
ggsave(filename = 'plots/rtnrchl_lag.png', plot = grtnrchl)
ggsave(filename = 'plots/rtocrchl_lag.png', plot = grtocrchl)
ggsave(filename = 'plots/rtprchl_lag.png', plot = grtprchl)
ggsave(filename = 'plots/areacchl_lag.png', plot = gcchlarea)
ggsave(filename = 'plots/rchlcnh4_lab.png', plot = gcnh4rchl)
ggsave(filename = 'plots/rchlcturb_lab.png', plot = gcturbrchl)
ggsave(filename = 'plots/rchlcchl_lab.png', plot = gcchlrchl)
ggsave(filename = 'plots/areaetoc_lab.png', plot = getocarea)
ggsave(filename = 'plots/rchletp_lag.png', plot = getprchl)
ggsave(filename = 'plots/rchleturb_lag.png', plot = geturbrchl)
ggsave(filename = 'plots/rchletn_lag.png', plot = getnrchl)
ggsave(filename = 'plots/rchldcbre_lag.png', plot = gdcbrerchl)
ggsave(filename = 'plots/areadcbre_lag.png', plot = gdcbrearea)
ggsave(filename = 'plots/gargrabaflow_lag.png', plot = gaflowgargrab)
ggsave(filename = 'plots/gargrabamaxstage_lag.png', plot = gamaxstagegargrab)
ggsave(filename = 'plots/gargrabrtoc_lag.png', plot = grTOCgargrab)
ggsave(filename = 'plots/gargrabgtpload_lag.png', plot = ggtploadgargrab)
ggsave(filename = 'plots/gargrabgdocload_lag.png', plot = ggdocloadgargrab)
ggsave(filename = 'plots/area_updatedacdoc_lag.png', plot = gacdocarea1)
ggsave(filename = 'plots/area_updateddcbre_lag.png', plot = gdcbrearea)
ggsave(filename = 'plots/gargrabcph_lag.png', plot = gcphgargrab)

##CCM graphs at the max lag for significant variables
#function to graph
graphccmlag <- function(dat, x, y, z, e, t, er){ # x = cause (string), y = effect (string), z = best lag
  par(mfrow = c(1, 1))
  df1 <- dat %>%
    dplyr::select(date, !!sym(x), !!sym(y)) %>%
    dplyr::rename(xvar = !!sym(x), yvar = !!sym(y))  # consistent column names for lag and ccm
  
df1$date <- ymd(df1$date)
df1[, c("xvar", "yvar")] <- scale(df1[, c("xvar", "yvar")])
  
df2 <- df1 %>%
  mutate(ll = lag(xvar, z)) %>%
  dplyr::select(date, yvar, ll) %>%
  drop_na()

libsize_str <- paste("6", nrow(df2)-12, "6")
ccm <- CCM(dataFrame = df2,
           E = e, # embedding dimension
           tau = -t, # embedding delay
           exclusionRadius = er,  # Theiler window
           target = "ll",       
           libSizes = libsize_str,
           columns = 'yvar',
           sample = 100,
           showPlot = FALSE,
           parameterList = TRUE,
           includeData = TRUE)
plot( x = ccm$LibMeans$LibSize,
      y = ccm$LibMeans[,2],
      main = paste( y, 'xmap', x),
      ylab = "Prediction skill", xlab = "Library size",
      ylim = range( 0, range(ccm$LibMeans[,2]), 1 ),
      type = 'l', col = 1, lwd = 1 )
# grid lines
abline( h = axTicks(2), col = rgb(0,0,0,0.2) )
abline( v = axTicks(1), col = rgb(0,0,0,0.2) )
abline( h = 0 )
# results of individual tests
points( x = ccm$CCM1_PredictStat$LibSize,
        y = ccm$CCM1_PredictStat$rho, 
        pch = 16, col = rgb(1,0,0,0.1)
)
# Redraw mean prediction skill curve
lines( x = ccm$LibMeans$LibSize,
       y = ccm$LibMeans[,2],
       lwd = 3, col = 1 )
p <- recordPlot()
return(p)
}

graphccmlag_rchlgtp <- function(dat, x, y, z, e, t, er){ # x = cause (string), y = effect (string), z = best lag
  
  df1 <- dat %>%
    dplyr::select(date, !!sym(x), !!sym(y)) %>%
    dplyr::rename(xvar = !!sym(x), yvar = !!sym(y))  # consistent column names for lag and ccm
  
  df1$date <- ymd(df1$date)
  df1[, c("xvar", "yvar")] <- scale(df1[, c("xvar", "yvar")])
  
  df2 <- df1 %>%
    mutate(ll = lag(xvar, z)) %>%
    dplyr::select(date, yvar, ll) %>%
    drop_na()
  
  libsize_str <- paste("6", nrow(df2)-12, "6")
  ccm <- CCM(dataFrame = df2,
             E = e, # embedding dimension
             tau = -t, # embedding delay
             exclusionRadius = er,  # Theiler window
             target = "ll",       
             libSizes = libsize_str,
             columns = 'yvar',
             sample = 100,
             showPlot = FALSE,
             parameterList = TRUE,
             includeData = TRUE)
  plot( x = ccm$LibMeans$LibSize,
        y = ccm$LibMeans[,2],
        main = 'Rankin Chlorophyll xmap Garfield Total Phosphorus',
        ylab = "Prediction skill", xlab = "Library size",
        ylim = range( 0, range(ccm$LibMeans[,2]), 1 ),
        type = 'l', col = 1, lwd = 1 )
  # grid lines
  abline( h = axTicks(2), col = rgb(0,0,0,0.2) )
  abline( v = axTicks(1), col = rgb(0,0,0,0.2) )
  abline( h = 0 )
  # results of individual tests
  points( x = ccm$CCM1_PredictStat$LibSize,
          y = ccm$CCM1_PredictStat$rho, 
          pch = 16, col = rgb(1,0,0,0.1)
  )
  # Redraw mean prediction skill curve
  lines( x = ccm$LibMeans$LibSize,
         y = ccm$LibMeans[,2],
         lwd = 3, col = 1 )
  p <- recordPlot()
  return(p)
}

graphccmlag_rchlgnh4 <- function(dat, x, y, z, e, t, er){ # x = cause (string), y = effect (string), z = best lag
  
  df1 <- dat %>%
    dplyr::select(date, !!sym(x), !!sym(y)) %>%
    dplyr::rename(xvar = !!sym(x), yvar = !!sym(y))  # consistent column names for lag and ccm
  
  df1$date <- ymd(df1$date)
  df1[, c("xvar", "yvar")] <- scale(df1[, c("xvar", "yvar")])
  
  df2 <- df1 %>%
    mutate(ll = lag(xvar, z)) %>%
    dplyr::select(date, yvar, ll) %>%
    drop_na()
  
  libsize_str <- paste("6", nrow(df2)-12, "6")
  ccm <- CCM(dataFrame = df2,
             E = e, # embedding dimension
             tau = -t, # embedding delay
             exclusionRadius = er,  # Theiler window
             target = "ll",       
             libSizes = libsize_str,
             columns = 'yvar',
             sample = 100,
             showPlot = FALSE,
             parameterList = TRUE,
             includeData = TRUE)
  plot( x = ccm$LibMeans$LibSize,
        y = ccm$LibMeans[,2],
        main = 'Rankin Chlorophyll xmap Garfield Ammonium',
        ylab = "Prediction skill", xlab = "Library size",
        ylim = range( 0, range(ccm$LibMeans[,2]), 1 ),
        type = 'l', col = 1, lwd = 1 )
  # grid lines
  abline( h = axTicks(2), col = rgb(0,0,0,0.2) )
  abline( v = axTicks(1), col = rgb(0,0,0,0.2) )
  abline( h = 0 )
  # results of individual tests
  points( x = ccm$CCM1_PredictStat$LibSize,
          y = ccm$CCM1_PredictStat$rho, 
          pch = 16, col = rgb(1,0,0,0.1)
  )
  # Redraw mean prediction skill curve
  lines( x = ccm$LibMeans$LibSize,
         y = ccm$LibMeans[,2],
         lwd = 3, col = 1 )
  p <- recordPlot()
  return(p)
}

#area - e = 3, t = 4, er = 5
glagacdocarea <- graphccmlag(dat, 'acdoc', 'mean_area', 5, 3, 4, 5)
glagacdocarea
glagamaxstagearea <-  graphccmlag(dat, 'amaxstage', 'mean_area', 0, 3, 4, 5) 
glagdcbrearea <- graphccmlag(dat, 'dcbre', 'mean_area', 10, 3, 4, 5)
glagrchlarea <- graphccmlag(dat, 'rchl', 'mean_area', 4, 3, 4, 5)
glagrtnarea <- graphccmlag(dat, 'rTN', 'mean_area', 0, 3, 4, 5)
glagrtparea <- graphccmlag(dat, 'rTP', 'mean_area', 0, 3, 4, 5)
glagcchlarea <- graphccmlag(dat, 'cchl', 'mean_area', 1, 3, 4, 5)
glagetocarea <- graphccmlag(dat, 'eTOC', 'mean_area', 5, 3, 4, 5)

#gchl - e = 4, t = 3, er = 4
laggphgchl <- graphccmlag(dat, 'gpH', 'gchl', 4, 4, 3, 4)
laggtpgchl <- graphccmlag(dat, 'gTP', 'gchl', 10, 4, 3, 4)

#northing - e = 3, t = 2, er = 4
lagacdocnorthing <- graphccmlag(dat, 'acdoc', 'northing', 7, 3, 2, 4) #nope

#rchl - e = 3, t = 3, er = 2
glaggchlrchl <- graphccmlag(dat, 'gchl', 'rchl', 11, 3, 3, 2)
glaggtprchl <- graphccmlag_rchlgtp(dat, 'gTP', 'rchl', 10, 3, 3, 2) #ish
glagcnh4rchl <- graphccmlag(dat, 'cNH4', 'rchl', 5, 3, 3, 2) #nope
glagdcbrerchl <- graphccmlag(dat, 'dcbre', 'rchl', 6, 3, 3, 2) #amazing
glagetprchl <- graphccmlag(dat, 'eTP', 'rchl', 2, 3, 3, 2) #nope
glagrtnrchl <- graphccmlag(dat, 'rTN', 'rchl', 0, 3, 3, 2)
glagrtprchl <- graphccmlag(dat, 'rTP', 'rchl', 0, 3, 3, 2)
glagjturbrchl <- graphccmlag(dat, 'jturb', 'rchl', 8, 3, 3, 2)
glaggnh4rchl <- graphccmlag_rchlgnh4(dat, 'gNH4', 'rchl', 3, 3, 3, 2) #ish
glaggtnrchl <- graphccmlag(dat, 'gTN', 'rchl', 11, 3, 3, 2) #ish

#jchl - e = 3, t = 4, er = 4
glagcDOjchl <- graphccmlag(dat, 'cDO', 'jchl', 1, 3, 4, 4)
glageTNjchl <- graphccmlag(dat, 'eTN', 'jchl', 3, 3, 4, 4)
glagechljchl <- graphccmlag(dat, 'echl', 'jchl', 12, 3, 4, 4)
glageTOCjchl <- graphccmlag(dat, 'eTOC', 'jchl', 3, 3, 4, 4)
glagjturbjchl <- graphccmlag(dat, 'jturb', 'jchl', 8, 3, 4, 4)
glagjsaljchl <- graphccmlag(dat, 'jsal', 'jchl', 2, 3, 4, 4)

#gpH - e = 4, t = 3, er = 4
lagactpgph <- graphccmlag(dat, 'actp', 'gpH', 1, 4, 3, 4)
laggnh4gph <- graphccmlag(dat, 'gNH4', 'gpH', 4, 4, 3, 4)

#gargrab - e = 2, t = 1, er = 3
lagaflowgargrab <- graphccmlag(dat, 'aflow', 'gargrabchl', 1, 2, 1, 3)
lagaflowgargrab
lagamaxstagegargrab <- graphccmlag(dat, 'amaxstage', 'gargrabchl', 3, 2, 1, 3)
lagrTOCgargrab <- graphccmlag(dat, 'rTOC', 'gargrabchl', 7, 2, 1, 3)
laggtploadgargrab <- graphccmlag(dat, 'gtpload', 'gargrabchl', 1, 2, 1, 3)
laggdocloadgargrab <- graphccmlag(dat, 'gdocload', 'gargrabchl', 1, 2, 1, 3)
lagcphgargrab <- graphccmlag(dat, 'cpH', 'gargrabchl', 1, 2, 1, 3)

#area - e = 3, t = 4, er = 5
par(mfrow = c(1, 1))
dev.off()
glagacdocarea1 <- graphccmlag(dat, 'acdoc', 'area_updated', 1,3,2,4)
glagacdocarea1
glagdcbrearea1 <- graphccmlag(dat, 'dcbre', 'area_updated', 6,3,2,4)
glagdcbrearea1

#S-mapping to look at relationships
#rchl and lag of dcbre

df2 <- dat %>%
  dplyr::select(date, gargrabchl, aflow) %>% 
  mutate(ll = lag(aflow, 1)) %>%
  dplyr::select(date, gargrabchl, ll) %>%
  drop_na()

libsize_str <- paste("6", nrow(df2)-12, "6")
smap_gargrabaflow <- SMap(dataFrame = df2,
           E = 2, # embedding dimension
           tau = -1, # embedding delay
           exclusionRadius = 3,  # Theiler window
           target = "gargrabchl",       
           lib = '1 60',
           pred = '61 88',
           embedded = T,
           columns = 'll gargrabchl',
           theta = 0.2)
smap_gargrabaflow$predictions
smap_gargrabaflow$coefficients

#rchl - e = 3, t = 3, er = 2
df3 <- dat %>%
  dplyr::select(date, rchl, dcbre) %>% 
  mutate(ll = lag(dcbre, 6)) %>%
  dplyr::select(date, rchl, ll) %>%
  drop_na()

libsize_str <- paste("6", nrow(df2)-12, "6")
smap_rchldcbre <- SMap(dataFrame = dat %>% dplyr::select(date, rchl, dcbre),
                          E = 3, # embedding dimension
                          tau = -3, # embedding delay
                          exclusionRadius = 2,  # Theiler window
                          target = "rchl",       
                          lib = '1 60',
                          pred = '61 88',
                          embedded = T,
                          columns = 'dcbre rchl',
                          theta = 0.5)
smap_rchldcbre$predictions
smap_rchldcbre$coefficients

SMap
?CCM

names(dat)
head(dat)
dat <- dat %>% mutate(date = ymd(date))
ggplot(dat)+
  geom_line(aes(x = date, y = lag(dcbre,6)))+
  geom_line(aes(x = date, y = rchl/20), color = 'green', inherit.aes = F)+
  theme_classic()

str(dat$date)
dat$date <- as.Date(dat$date)
dat$acdoc <- dat2$acdoc
dat2 <- dat_int
dat2$date <- as.Date(dat2$date)
str(aflow)

ggplot(aflow)+
  geom_line(aes(x = date, y = aflow))+
  theme_classic()
ggplot(dat)+
  geom_line(aes(x = date, y = gdocload), color = 'blue')+
  geom_line(data = dat2, aes(x = date, y = acdoc*30), color = 'green', inherit.aes = F)+
  scale_x_date(date_breaks = "1 month", date_labels = "%m")
  theme_classic()

ggplot(dat)+
  geom_line(aes(x = date, y = acdoc))+
  theme_classic()

monthly_summary <- dat %>%
  mutate(month = month(date, label = TRUE, abbr = TRUE)) %>% # Extracts "Jan", "Feb", etc.
  group_by(month) %>%
  summarise(
    docload_mean = mean(gdocload, na.rm = TRUE),
    doc_mean = mean(acdoc, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(doc_mean = doc_mean*30) %>% 
  pivot_longer(
    cols = c(docload_mean, doc_mean),
    names_to = "variable",
    values_to = "mean_value"
  ) 

# 2. Plot both monthly averages on a 12-month x-axis
ggplot(monthly_summary, aes(x = month, y = mean_value, color = variable, group = variable)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  scale_color_manual(
    values = c("docload_mean" = "#1f77b4", "doc_mean" = "#ff7f0e"),
    labels = c("doc", "docload") # Custom legend names
  ) +
  labs(
    title = "8-Year Monthly Average Comparison",
    x = "Month",
    y = "Mean Value",
    color = "Metric"
  ) +
  theme_minimal()
