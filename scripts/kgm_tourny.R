
library(readxl)

setwd("~/CMP/data")
dat <- read.csv('os_kotb_winners.csv',skip=1)
records <- read_xlsx('SKA_records.xlsx',skip=1)

season_year <- unlist(strsplit(dat$Season.Year, " ", fixed = TRUE))
season_year[1:40]
season_year[41:140]

year <- c(season_year[1:40][seq(1,40,2)], season_year[41:140][seq(2,100,2)]) |>
  as.numeric()
season <- c(season_year[1:40][seq(2,40,2)], season_year[41:140][seq(1,100,2)])

kgm_trn <- data.frame(year, season, wt_lbs = as.numeric(dat[,2]))
kgm_trn <- kgm_trn[order(kgm_trn$year, kgm_trn$season),]
kgm_trn <- kgm_trn[!duplicated(kgm_trn), ]

plot(kgm_trn$year, kgm_trn$wt_lbs, type = "p", pch = 19, col = "blue",
     xlab = "Year", ylab = "Weight (lbs)", main = "Weight of KOTB Winners Over the Years")


records$Weight <- gsub(' lbs.', '',records$Weight) |> as.numeric()
records$Year <- as.numeric(records$Year)
records$cat <- cut(records$Weight, breaks = c(50,60,70,100))
table(records$Year, records$cat)

hist(records$Weight, breaks = 20, col = "lightblue", main = "Distribution of SKA Records Weights",
     xlab = "Weight (lbs)", ylab = "Frequency")
