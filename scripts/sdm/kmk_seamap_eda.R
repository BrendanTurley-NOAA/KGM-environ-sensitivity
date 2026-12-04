### regional papers
# https://www.sciencedirect.com/science/article/pii/S016578361730111X
# https://academic.oup.com/icesjms/article/76/6/1748/5479986
# https://academic.oup.com/icesjms/article/75/1/158/3958179

rm(list = ls())
library(dplyr)
library(geosphere)
library(lubridate)
library(mgcv)
library(NISTunits)
library(scales)
library(units)
library(randomForest)


### KMK sdm using seamap trawl data
### Scomberomorus cavalla


### load data
setwd("~/data/seamap/SEAMAPDATAV3CSV")

vessel <- read.csv('VESSELS.csv')
cruise <- read.csv('cruises.csv')
sta <- read.csv('STAREC.csv')
env <- read.csv('ENVREC.csv')
invrec <- read.csv('INVREC.csv')
catch <- read.csv('BGSREC.csv')
lthfreq <- read.csv('GLFREC.csv')
bcodes <- read.csv('BIOCODES.csv')
# merrec <- read.csv('MERREC.csv')

### EDA
sta$ymd <- mdy(sta$MO_DAY_YR)

### subset for kmk
kmk <- bcodes[grep('Scomberomorus cavalla', bcodes$TAXON, ignore.case = T),]
catch_kmk <- subset(catch, BIO_BGS %in% kmk$BIOCODE)
# merrec_kmk <- subset(merrec, BGSID %in% catch_kmk$BGSID)
lthfreq_kmk <- subset(lthfreq, BGSID %in% unique(catch_kmk$BGSID))

sta_kmk <- subset(sta, STATIONID %in% catch_kmk$STATIONID)
sta_kmk0 <- subset(sta, is.element(CRUISEID, sta_kmk$CRUISEID)) |>
  subset(!is.element(STATIONID, sta_kmk$STATIONID))

### only shrimp trawl gear size 40
gear_sta_id <- subset(invrec, GEAR_SIZE==40 & GEAR_TYPE=='ST', select = 'STATIONID')
catch_kmk <- subset(catch_kmk, STATIONID %in% unique(gear_sta_id$STATIONID))
sta_kmk <- subset(sta_kmk, STATIONID %in% unique(gear_sta_id$STATIONID))
sta_kmk0 <- subset(sta_kmk0, STATIONID %in% unique(gear_sta_id$STATIONID))

plot(sta_kmk0$DECSLON,sta_kmk0$DECSLAT, asp = 1, col = 2, pch = 3)
points(sta_kmk$DECSLON,sta_kmk$DECSLAT, col = 1)

hist(year(sta_kmk$ymd), breaks = seq(1982.5,2024.5,1))
hist(year(sta_kmk0$ymd), breaks = seq(1982.5,2024.5,1))


### pull location (lon/lat), date-time, cruise, vessel, kmk # and weight, depth, sst, chl, sbt, wind sp and dir, wave ht and dir, air temp, air press
# join cruise, vessel, station, env, catch
# Join keys:
# CRUISEID    — Links all tables to their parent cruise
# STATIONID   — Links station-level tables to STAREC
# INVRECID    — Links BGSREC to its INVREC gear deployment
# BGSID       — Links GLFREC/MERREC to their BGSREC species record
# CTDID       — Links CTDCASTREC depth bins to their CTD cast header
# VESSEL + CRUISE_NO + P_STA_NO — Natural composite key (present in most tables)

# sta_cr <- left_join(sta, cruise, by = 'CRUISEID')
# sta_kmk <- subset(sta, STATIONID %in% catch_kmk$STATIONID)

all_merge <- merge(catch_kmk, sta, by = c('STATIONID', 'CRUISEID', 'VESSEL', 'CRUISE_NO', 'P_STA_NO'), all.x = T) |>
  merge(env, by = c('STATIONID', 'CRUISEID', 'VESSEL', 'CRUISE_NO', 'P_STA_NO'), all.x = T) |>
  merge(cruise, by = c('CRUISEID', 'VESSEL', 'CRUISE_NO'), all.x = T) |>
  merge(invrec, by = c('INVRECID','STATIONID', 'CRUISEID', 'VESSEL', 'CRUISE_NO', 'P_STA_NO'), all.x = T) |>
  subset(OP=='')

### add stations with zero kmk but from the cruises that did catch kmk
all0_merge <- merge(sta_kmk0, env, by = c('STATIONID', 'CRUISEID', 'VESSEL', 'CRUISE_NO', 'P_STA_NO'), all.x = T) |>
  merge(cruise, by = c('CRUISEID', 'VESSEL', 'CRUISE_NO'), all.x = T) |>
  merge(invrec, by = c('STATIONID', 'CRUISEID', 'VESSEL', 'CRUISE_NO', 'P_STA_NO'), all.x = T) |>
  # merge(invrec, by = c('INVRECID','STATIONID', 'CRUISEID', 'VESSEL', 'CRUISE_NO', 'P_STA_NO'), all.x = T) |>
  subset(OP=='')

# table(all_merge$OP,useNA = 'always')
# table(all_merge$HAULVALUE,useNA = 'always')

### effort: mins, distance, km^2 = vessel_spd(kt) * 1.85184(kph) * min_fish/60 * gear_size(ft) * .3048/1000(km)
all_merge <- all_merge |>
  mutate(VESSEL_SPD = set_units(VESSEL_SPD, knots) |> set_units(km/h),
         hrs_fish = set_units(MIN_FISH / 60, hours),
         GEAR_SIZE = set_units(GEAR_SIZE, feet) |> set_units(km),
         dist_fish = VESSEL_SPD * hrs_fish,
         effort_km2 = dist_fish * GEAR_SIZE)

all0_merge <- all0_merge |>
  mutate(VESSEL_SPD = set_units(VESSEL_SPD, knots) |> set_units(km/h),
         hrs_fish = set_units(MIN_FISH / 60, hours),
         GEAR_SIZE = set_units(GEAR_SIZE, feet) |> set_units(km),
         dist_fish = VESSEL_SPD * hrs_fish,
         effort_km2 = dist_fish * GEAR_SIZE)

### take mean location and depth
all_merge <- all_merge |>
  rowwise() |>
  mutate(lon = mean(c(DECSLON, DECELON), na.rm = T),
         lat = mean(c(DECSLAT, DECELAT), na.rm = T),
         depth = mean(c(DEPTH_SSTA, DEPTH_ESTA), na.rm = T))
all0_merge <- all0_merge |>
  rowwise() |>
  mutate(lon = mean(c(DECSLON, DECELON), na.rm = T),
         lat = mean(c(DECSLAT, DECELAT), na.rm = T),
         depth = mean(c(DEPTH_SSTA, DEPTH_ESTA), na.rm = T))

### convert dates
all_merge$tz <- recode_values(all_merge$TIME_ZN,
                              3 ~ 'America/Chicago',
                              4 ~ 'America/Chicago',
                              5 ~ 'America/Halifax',
                              8 ~ 'UTC')
all0_merge$tz <- recode_values(all0_merge$TIME_ZN,
                               2 ~ 'America/New_York',
                               3 ~ 'America/Chicago',
                               4 ~ 'America/Chicago',
                               5 ~ 'America/Halifax',
                               8 ~ 'UTC')

start_dt_ls <- ymd_hms(all_merge$START_DATE) |> as.list()
all_merge$start_utc <- ymd_hms('1900-01-01 01:01:01')
### each one have different TZ; convert to UTC
# force_tz then with_tz
for(i in 1:length(start_dt_ls)){
  all_merge$start_utc[i] <- force_tz(start_dt_ls[[i]], tzone = all_merge$tz[i]) |>
    with_tz(tzone = 'UTC') #|> paste()
}

start0_dt_ls <- ymd_hms(all0_merge$START_DATE) |> as.list()
all0_merge$start_utc <- ymd_hms('1900-01-01 01:01:01')
### each one have different TZ; convert to UTC
# force_tz then with_tz
for(i in 1:length(start0_dt_ls)){
  all0_merge$start_utc[i] <- force_tz(start0_dt_ls[[i]], tzone = all0_merge$tz[i]) |>
    with_tz(tzone = 'UTC')
}

### fill in missing tow lengths; all_merge[,c('LONGITUDE','LATITUDE')] not reliable
tow_lth <- distm(all_merge[,c('DECSLON','DECSLAT')],
                 all_merge[,c('DECELON','DECELAT')]) |> set_units(m) |> 
  diag() |> set_units(km)
all_merge$dist_fish[which(is.na(all_merge$dist_fish))] <- tow_lth[which(is.na(all_merge$dist_fish))]

# tow0_lth <- distm(all0_merge[,c('DECSLON','DECSLAT')],
#                  all0_merge[,c('DECELON','DECELAT')]) |> set_units(m) |> 
#   diag() |> set_units(km)
tow0_lth <- all0_merge |>
  rowwise() |>
  mutate(
    distance_meters = distm(
      c(DECSLON,DECSLAT), 
      c(DECELON,DECELAT), 
      fun = distHaversine
    )[, 1]
  ) |>
  ungroup() |>
  select(STATIONID, distance_meters)
all0_merge$dist_fish[which(is.na(all0_merge$dist_fish))] <- tow0_lth$distance_meters[which(is.na(all0_merge$dist_fish))]

# plot(all_merge$dist_fish, tow_lth, asp = 1,
# panel.first = abline(0,1, col = 2, lwd = 2, lty = 5))
# plot(all_merge[,c('DECSLON','DECSLAT')], asp = 1)
# points(all_merge[,c('DECELON','DECELAT')], col = 2)

remove0 <- function(x, col = c('hrs_fish','dist_fish','effort_km2','depth')) {
  x <- drop_units(x)
  for(i in 1:length(col)){
    tmp <- x[,col[i]]
    ind <- which(tmp==0 | is.na(tmp))
    if(length(ind)>0){
      x <- x[-ind, ]
    }
  }
  x
}

all_merge <- remove0(all_merge)
all0_merge <- remove0(all0_merge)

### outlier removal function
outlier_rm <- function(x, col = c('depth', 'WIND_SPD',
                                  'CHLORSURF', 'CHLORMAX',
                                  'OXYSURF', 'OXYMAX')) {
  x <- drop_units(x)
  for(i in 1:length(col)){
    tmp <- x[,col[i]]
    out_thres <- quantile(tmp, .9995, na.rm = T)
    ind <- which(tmp>out_thres | is.na(tmp))
    if(length(ind)>0){
      x <- x[-ind, ]
    }
  }
  x
}

# all_merge2 <- outlier_rm(all_merge)


### use the operation code in invrec and haulvalue in starec to filter for quality
### things to poder:
# 1 which location data to use (start, stop, ctd); take midpoint of start and stop of tow
# 2 which time of day to use (start, stop, ctd); take midpoint of start and stop of tow
# 3 which environmental data to use ; quick suggests that the env data is more complete; but many fields are NA
# 4 when to use: "CNT" versus "CNTEXP" and "SAMPLE_BGS" versus "SELECT_BGS##"
### Terms for Individual Counts and Weights:
#### CNT = Total count of a processed organism.
#### CNTEXP = Expanded total count of a processed organism accounting for sub-sampling.
#### SAMPLE_BGS = Total weight of a processed organism.
#### SELECT_BGS = Expanded total weight of a processed organism accounting for sub-sampling.
# cbind(catch_kmk$CNT, catch_kmk$CNTEXP, catch_kmk$SAMPLE_BGS, catch_kmk$SELECT_BGS) |> View()

### simple model 1
### cpue ~ sst + sss + schl + depth + lon + lat + jday + hour + year

kmk_pos <- all_merge |> 
  select(CNTEXP, SELECT_BGS, effort_km2, dist_fish, MIN_FISH, hrs_fish, lon, lat,
         TIME_MIL, TIME_EMIL, tz, START_DATE, start_utc, depth, TEMP_SSURF, TEMP_BOT,
         WIND_SPD, TEMPSURF, TEMPMID, TEMPMAX, SALSURF, SALMID, SALMAX, CHLORSURF, 
         CHLORMID, CHLORMAX, OXYSURF, OXYMID, OXYMAX, TURBSURF, TURBMID, TURBMAX)
kmk_pos$cpue <- kmk_pos$SELECT_BGS / kmk_pos$effort_km2 #|> drop_units()
kmk_pos$cpue2 <- kmk_pos$SELECT_BGS / kmk_pos$hrs_fish #|> drop_units()
kmk_pos$lcpue2 <- log10(kmk_pos$SELECT_BGS / kmk_pos$hrs_fish) #|> drop_units()
kmk_pos$npue <- kmk_pos$CNTEXP / kmk_pos$effort_km2 #|> drop_units()
kmk_pos$npue2 <- kmk_pos$CNTEXP / kmk_pos$hrs_fish #|> drop_units()
kmk_pos$jday <- kmk_pos$start_utc |> yday()
kmk_pos$TIME_MIL <- sprintf('%04d', kmk_pos$TIME_MIL)
kmk_pos$hour <- paste0(substr(kmk_pos$TIME_MIL,1,2),':',substr(kmk_pos$TIME_MIL,3,4)) |>
  hm() |> lubridate::hour()
kmk_pos$year <- year(kmk_pos$start_utc) |> as.factor()
kmk_pos$month <- month(kmk_pos$start_utc) |> as.factor()

kmk_neg <- all0_merge |> 
  select(effort_km2, dist_fish, MIN_FISH, hrs_fish, lon, lat, TIME_MIL, TIME_EMIL,
         tz, START_DATE, start_utc, depth, TEMP_SSURF, TEMP_BOT, WIND_SPD, TEMPSURF,
         TEMPMID, TEMPMAX, SALSURF, SALMID, SALMAX, CHLORSURF, CHLORMID, CHLORMAX, 
        OXYSURF, OXYMID, OXYMAX, TURBSURF,TURBMID, TURBMAX)
kmk_neg$SELECT_BGS <- kmk_neg$CNTEXP <- 0
kmk_neg$cpue <- kmk_neg$SELECT_BGS / kmk_neg$effort_km2 #|> drop_units()
kmk_neg$cpue2 <- kmk_neg$SELECT_BGS / kmk_neg$hrs_fish #|> drop_units()
kmk_neg$npue <- kmk_neg$CNTEXP / kmk_neg$effort_km2 #|> drop_units()
kmk_neg$npue2 <- kmk_neg$CNTEXP / kmk_neg$hrs_fish #|> drop_units()
kmk_neg$jday <- kmk_neg$start_utc |> yday()
kmk_neg$TIME_MIL <- sprintf('%04d', kmk_neg$TIME_MIL)
kmk_neg$hour <- paste0(substr(kmk_neg$TIME_MIL,1,2),':',substr(kmk_neg$TIME_MIL,3,4)) |>
  hm() |> lubridate::hour()
kmk_neg$year <- year(kmk_neg$start_utc) |> as.factor()
kmk_neg$month <- month(kmk_neg$start_utc) |> as.factor()

### combined
sub <- sample(1:nrow(kmk_neg),nrow(kmk_neg)*.1)
kmk_com <- rbind(kmk_pos, kmk_neg[sub,])

setwd("c:/Users/brendan.turley/Documents/R_projects/KGM-environ-sensitivity/data")
save(kmk_pos, kmk_neg, file = "kmk_smdat.RData")

par(mfrow=c(2,2))
plot(kmk_pos$lon, kmk_pos$lat, cex = log10(kmk_pos$cpue), asp = 1, pch = 21, bg = alpha('gray20',.2))
plot(kmk_pos$lon, kmk_pos$lat, cex = log10(kmk_pos$cpue2), asp = 1, pch = 21, bg = alpha('gray20',.2))
plot(kmk_pos$lon, kmk_pos$lat, cex = log10(kmk_pos$npue), asp = 1, pch = 21, bg = alpha('gray20',.2))
plot(kmk_pos$lon, kmk_pos$lat, cex = log10(kmk_pos$npue2), asp = 1, pch = 21, bg = alpha('gray20',.2))

hist(kmk_pos$lon,breaks=seq(-100,-80,.1),xlim=c(-90,-85))
hist(kmk_pos$start_utc |> month())
hist(kmk_pos$start_utc |> year())

plot(kmk_neg$lon, kmk_neg$lat, asp = 1)
hist(kmk_neg$lon,breaks=seq(-100,-80,.1),xlim=c(-90,-85))
hist(kmk_neg$start_utc |> month())
hist(kmk_neg$start_utc |> year())

# kmk_pos <- subset(kmk_pos, lon<=(-88))
# kmk_neg <- subset(kmk_neg, lon<=(-88))

cpue_model1 <- gam(
  cpue2 ~ s(TEMPSURF,k=6) + 
    s(TEMP_BOT,k=6) +
    s(SALSURF,k=6) + 
    s(SALMAX,k=6) + 
    s(CHLORSURF,k=6) + 
    s(CHLORMAX,k=6) + 
    s(OXYSURF,k=6) + 
    s(OXYMAX,k=6) + 
    s(WIND_SPD,k=6) +
    s(depth,k=6) +
    te(lon, lat, k=6) +               # 2D spatial smooth; alt: s(lon, lat)
    # s(lon, lat, bs = 'sos') +
    # s(hour, bs = "cc", k=6) +        # Cyclic smooth for hour of day (wraps around)
    s(hour, bs = "cc", k=6) +        # Cyclic smooth for hour of day (wraps around)
    # s(jday, bs = "cc", k=6) +        # Cyclic smooth for Julian day (wraps around)
    # month +
    # s(year, bs = 're'), # Year treated as a factor/fixed effect
    year, 
    # s(year),            
  data = kmk_pos,            # Replace with your dataset name
  # family=gaussian(),
  family = tw(), # Tweedie distribution (ideal for zero-inflated CPUE)
  method = "REML"                    # Restricted Maximum Likelihood (highly recommended)
)
summary(cpue_model1)
AIC(cpue_model1)
gam.check(cpue_model1, old.style=F, type=c("response"))
plot(cpue_model1, pages=1, scale=F, shade=T, seWithMean=T,scheme=2,rug=T,residuals=F)
vis.gam(cpue_model1, view = c('lon','lat'), plot.type = 'contour', lp = 1, #type = 'response',
        n.grid = 100, too.far = 0.05, color = "heat", asp = 1)
points(kmk_pos$lon, kmk_pos$lat, pch = '.')

kt <- 6
cpue_model1.1 <- gam(
  lcpue2 ~ s(TEMPSURF, bs = 'tp', k = kt) + 
    s(TEMP_BOT, bs = 'tp', k = kt) +
    s(SALSURF, bs = 'tp', k = kt) + 
    s(SALMAX, bs = 'tp', k = kt) +
    s(CHLORSURF, bs = 'tp', k = kt) + 
    s(CHLORMAX, bs = 'tp', k = kt) +
    s(OXYSURF, bs = 'tp', k = kt) + 
    s(OXYMAX, bs = 'tp', k = kt) +
    s(WIND_SPD, bs = 'tp', k = kt) +
    s(depth, bs = 'tp', k = kt) +
    te(lon, lat, k = kt) +               # 2D spatial smooth; alt: s(lon, lat)
    # s(lat, lon, bs = 'sos') +
    # s(hour, bs = "cc", k = kt) +        # Cyclic smooth for hour of day (wraps around)
    s(hour, bs = "cc", k = kt) +        # Cyclic smooth for hour of day (wraps around)
    # s(jday, bs = "cc", k = kt) +        # Cyclic smooth for Julian day (wraps around)
    month +
    # s(year, bs = 're'), # Year treated as a factor/fixed effect
    year, 
  # s(year),            
  data = kmk_pos,            # Replace with your dataset name
  family = gaussian(),
  # family = tw(), # Tweedie distribution (ideal for zero-inflated CPUE)
  method = "REML"                    # Restricted Maximum Likelihood (highly recommended)
)
summary(cpue_model1.1)
AIC(cpue_model1.1)
gam.check(cpue_model1.1, old.style=F, type=c("response"))
plot(cpue_model1.1, pages=1, scale=F, shade=T, seWithMean=T,scheme=2,rug=T,residuals=F)
vis.gam(cpue_model1.1, view = c('lon','lat'), plot.type = 'contour', lp = 1, type = 'response',
        n.grid = 100, too.far = 0.05, color = "heat", asp = 1)
points(kmk_pos$lon, kmk_pos$lat, pch = '.')


cpue_model2 <- gam(
  cpue2 ~ s(TEMPSURF,k=6) + 
    s(TEMP_BOT) +
    # s(SALSURF,k=6) +
    # s(SALMAX) + 
    s(CHLORSURF,k=6) +
    # s(CHLORMAX) + 
    # s(OXYSURF,k=6) + 
    # s(OXYMAX) + 
    # s(WIND_SPD,k=6) +
    s(depth,k=6) +
    # te(lon, lat, k=6) +               # 2D spatial smooth; alt: s(lon, lat)
    # s(lon, lat, bs = 'sos') +
    # s(hour, bs = "cc", k=6) +        # Cyclic smooth for hour of day (wraps around)
    # s(hour, bs = "cc", k=6) +        # Cyclic smooth for hour of day (wraps around)
    # s(jday, bs = "cc", k=6) +        # Cyclic smooth for Julian day (wraps around)
    # month +
    year, # Year treated as a factor/fixed effect
  # s(year),            
  data = kmk_pos,            # Replace with your dataset name
  # family=gaussian(),
  family = tw(), # Tweedie distribution (ideal for zero-inflated CPUE)
  method = "REML"                    # Restricted Maximum Likelihood (highly recommended)
)
summary(cpue_model2)
AIC(cpue_model2)
gam.check(cpue_model2, old.style=F, type=c("response"))
plot(cpue_model2, pages=1, scale=F, shade=T, seWithMean=T,scheme=2,rug=T,residuals=F)


cpue_model2 <- gam(
  cpue2 ~ s(TEMPSURF) + 
    # s(TEMP_BOT) +
    s(SALSURF) + 
    # s(SALMAX) + 
    s(CHLORSURF) + 
    # s(CHLORMAX) + 
    s(OXYSURF) + 
    # s(OXYMAX) + 
    s(WIND_SPD) +
    s(depth) +
    te(lon, lat) +               # 2D spatial smooth; alt: s(lon, lat)
    # s(lon, lat, bs = 'sos') +
    s(hour, bs = "cc") +        # Cyclic smooth for hour of day (wraps around)
    # s(jday, bs = "cc") +        # Cyclic smooth for Julian day (wraps around)
    month +
    year, # Year treated as a factor/fixed effect
  data = kmk_com,            # Replace with your dataset name
  # family=gaussian(),
  family = tw(), # Tweedie distribution (ideal for zero-inflated CPUE)
  method = "REML"                    # Restricted Maximum Likelihood (highly recommended)
)
summary(cpue_model2)
AIC(cpue_model2)
gam.check(cpue_model2, old.style=F, type=c("response"))
plot(cpue_model2, pages=1, scale=F, shade=T, seWithMean=F, scheme=2,rug=T,residuals=F)
vis.gam(cpue_model2, view = c('lon','lat'), plot.type = 'contour', lp = 1, #type = 'response',
        n.grid = 100, too.far = 0.05, color = "heat", asp = 1)
points(kmk_pos$lon, kmk_pos$lat, pch = '.')


### questions to consider
# Species distribution model (SDM) versus ecological niche model (ECM)
# which variables are of interest depends on availability both in constructing model and making predictions
# build SDM and compare to ECM, also compare to hypothetical species model
### https://esajournals.onlinelibrary.wiley.com/doi/10.1002/ecm.1486
### https://nsojournals.onlinelibrary.wiley.com/doi/10.1111/ecog.01388
### https://www.sciencedirect.com/science/article/pii/S111098232600061X#s0140
### https://rangeshifter.github.io/software/rangeshiftr/
### https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/2041-210X.13076
### https://www.r-bloggers.com/2024/03/how-to-interpret-and-report-nonlinear-effects-from-generalized-additive-models/
### https://easystats.github.io/bayestestR/
### https://github.com/paul-buerkner/brms
### https://rspatial.org/raster/sdm/index.html
### https://github.com/helixcn/sdm_r_packages
### https://kevintshoemaker.github.io/NRES-746/GAMs_Lab.html
### https://noamross.github.io/gams-in-r-course/
### https://ecocast-plus.github.io/operationalization/gulf/pelagic_longline.html

### sdmtbm
### gbm or xgboost

