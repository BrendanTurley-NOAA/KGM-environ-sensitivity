### king mackerel migration isoclines
### 20 - 26 degree celsius (Manooch 1979)

library(terra)
library(ncdf4)

lower <- 20
upper <- 26

# define years  --------------------------------
styear <- 1985
enyear <- 2025

# define spatial domain  --------------------------------
min_lon <- -98
max_lon <- -80
min_lat <- 18
max_lat <- 31

burl <- 'https://www.ngdc.noaa.gov/thredds/dodsC/global/ETOPO2022/60s/60s_bed_elev_netcdf/ETOPO_2022_v1_60s_N90W180_bed.nc'
bdat <- nc_open(burl)
# crs <- 'EPSG:4326'

ln <- ncvar_get(bdat, 'lon')
ln_i <- which(ln >= min_lon & ln <= max_lon)
lt <- ncvar_get(bdat, 'lat')
lt_i <- which(lt >= min_lat & lt <= max_lat)

bathy <- ncvar_get(
  bdat,
  'z',
  start = c(ln_i[1], lt_i[1]),
  count = c(length(ln_i), length(lt_i))
)
# bathy <- ncvar_get(bdat, 'Band1',
#                    start = c(ln_i[1],lt_i[1]),
#                    count = c(length(ln_i), length(lt_i)))
nc_close(bdat)

bathy[which(bathy > -10 | bathy < -100)] <- NA
bathy[which(!is.na(bathy))] <- 1

bathy_r <- rast(
  t(bathy[, ncol(bathy):1]),
  crs = "EPSG:4326"
) #|> as.polygons()
ext(bathy_r) <- c(min(ln[ln_i]), max(ln[ln_i]), min(lt[lt_i]), max(lt[lt_i]))
bathy <- as.polygons(bathy_r)

setwd("~/data/shapefiles/gulf_iho")
iho <- vect('iho.shp') |> makeValid()

gulf_shelf <- terra::intersect(bathy, iho)
# plot(gulf_shelf)

### load coral watch temperature data lon/lat
url <- 'https://www.ncei.noaa.gov/thredds-ocean/dodsC/crw/5km/v3.1/nc/v1.0/daily/sst/1985/coraltemp_v3.1_19850101.nc'
dat <- nc_open(url)

lon <- ncvar_get(dat, 'lon')
lat <- ncvar_get(dat, 'lat')

i_lon <- which(lon >= (min_lon) & lon <= (max_lon))
i_lat <- which(lat <= (max_lat) & lat >= (min_lat))
lons <- lon[i_lon]
lats <- lat[i_lat]
### can use these if server is down
lons <- min_lon:max_lon
lats <- min_lat:max_lat

setwd(
  "c:/Users/brendan.turley/Documents/R_projects/esr-indicator-scratch/data/intermediate_files"
)
# raster_list <- list()
sst_list <- vector("list", length(styear:enyear))

# hci_ts2 <- matrix(NA, length(styear:enyear), 366)
for (i in styear:enyear) {
  cat(i, '\n')
  tmp <- paste0('ct_sst_', i) |> readRDS()
  sst_r <- rast(aperm(tmp$sst[, 260:1, ], c(2, 1, 3)), crs = "EPSG:4326")
  ext(sst_r) <- c(range(lons), range(lats))
  time(sst_r) <- as.Date(tmp$time)

  sst_monthly <- tapp(sst_r, index = "months", fun = "mean", na.rm = TRUE)
  names(sst_monthly) <- month.abb
  time(sst_monthly) <- as.Date(paste0(i, "-", 1:12, "-01"))

  # plot(sst_monthly)

  sst_list[[i - styear + 1]] <- sst_monthly

  # sst_r <- crop(sst_r, gulf_shelf) |> mask(gulf_shelf)

  # ### find number of cells per time step x > 20 & x < 26 in raster sst_r
  # hot_cells <- sst_r >= lower & sst_r <= upper
  # valid_cells <- !is.na(sst_r)
  # ### sum per time step
  # hot_count <- global(hot_cells, sum, na.rm = TRUE)
  # valid_count <- global(valid_cells, sum, na.rm = TRUE)
  # hci_ts2[which(i == (styear:enyear)), 1:nrow(hot_count)] <- unlist(hot_count / valid_count)
}
sst_brick <- rast(sst_list)   # all years × 12 months stacked as layers
writeRaster(sst_brick, "sst_monthly_all_years.tif", overwrite = TRUE)

sst_monthly <- tapp(sst_brick, index = "months", fun = "mean", na.rm = TRUE)
names(sst_monthly) <- month.abb


plot(sst_monthly[[1]])                       # filled raster
contour(sst_monthly[[1]], add = TRUE, levels = c(lower, upper), col = 'red', lwd = 2)        # contour lines on top


r <- sst_monthly
band <- ifel(r >= 20 & r <= 26, r, NA)

plot(r, col = "grey90", legend = FALSE, fun = function () {
  # plot(band, add = TRUE, col = "forestgreen", legend = FALSE)
  contour(r, levels = c(20, 26), add = TRUE, lwd = 1.5)
})
plot(band, col = "forestgreen", legend = FALSE)

r <- sst_monthly[[1]]
band <- ifel(r >= 20 & r <= 26, r, NA)
plot(r, col = "grey90", legend = FALSE)
plot(band, add = TRUE, col = "forestgreen", legend = FALSE)
contour(r, levels = c(20, 26), add = TRUE, lwd = 1.5)

band_poly <- as.polygons(r >= 20 & r <= 26, dissolve = TRUE)
band_poly <- band_poly[band_poly[[1]] == 1]   # keep the TRUE area

plot(r, col = "grey90", legend = FALSE)
plot(band_poly, add = TRUE, col = adjustcolor("tomato", 0.5), border = NA)
contour(r, levels = c(20, 26), add = TRUE)

tt <- time(sst_brick)
cols <- cmocean::cmocean('thermal')(20)
brks <- seq(0,1, length.out = 21)


setwd('c:/Users/brendan.turley/Documents/R_projects/KGM-environ-sensitivity/figures')
png('kgm_migration_isoclines.png', width = 12, height = 8, units = 'in', res = 300)
par(mfrow = c(3,4), mar = c(3,3,2,1))
for(i in 1:12) {
  ### create polygons for the 20-26 degree band using sst_brick
  mth <- sst_brick[[as.integer(format(tt, "%m")) == i]]
  mth_m <- mean(mth, na.rm = TRUE)
  
  band <- ifel(mth >= 20 & mth <= 26, 1, NA)
  band_sum <- sum(band, na.rm = TRUE)/41
  # plot(band_sum)
  # plot(band_sum, breaks = c(.025, .25, .5, .75, .975, 1))


  # plot(mth_m, col = 'gray', legend = F, main = month.abb[i],
  #   ext = ext(-88, -80, 24, 31), xlab = 'Longitude', ylab = 'Latitude')  
  # plot(band_sum, add= T, col = cmocean::cmocean('speed', direction = 1)(20),
  #   range = c(0,1), type = 'continuous',
  #   plg = list(cex = 0.8, pos = 'right', lwd = 1.5, tick = 'out'))
  # contour(mth_m, levels = c(20, 26), add = TRUE, lwd = 3, col = 'blue')


  # band_poly <- as.polygons(mth[[i]] >= 20 & mth[[i]] <= 26, dissolve = T)
  band_poly <- as.polygons(mth_m >= 20 & mth_m <= 26, dissolve = T)
  band_poly <- band_poly[band_poly[[1]] == 1]   # keep the TRUE area

   plot(mth_m, col = 'gray', legend = F, main = month.abb[i],
    ext = ext(-90, -80, 24.5, 31), xlab = 'Longitude', ylab = 'Latitude') 
    if(nrow(band_poly) > 0){
      plot(band_poly, add = T, col = adjustcolor("gray20", 0.5), border = NA)
      contour(mth_m, levels = c(20, 26), add = TRUE, lwd = 3, col = c('blue','red'))
    }
  
}
dev.off()


setwd('c:/Users/brendan.turley/Documents/R_projects/KGM-environ-sensitivity/figures')
png('kgm_migration_isoclines2.png', width = 12, height = 8, units = 'in', res = 300)
par(mfrow = c(3,4), mar = c(3,3,2,1))
for(i in 1:12) {
  ### create polygons for the 20-26 degree band using sst_brick
  mth <- sst_brick[[as.integer(format(tt, "%m")) == i]]
  mth_m <- mean(mth, na.rm = TRUE)
  
  band <- ifel(mth >= 20 & mth <= 26, 1, NA)
  band_sum <- sum(band, na.rm = TRUE)/41
  # plot(band_sum)
  # plot(band_sum, breaks = c(.025, .25, .5, .75, .975, 1))


  plot(mth_m, col = 'gray', legend = F, main = month.abb[i],
    ext = ext(-88, -80, 24, 31), xlab = 'Longitude', ylab = 'Latitude')  
  plot(band_sum, add= T, col = cmocean::cmocean('speed', direction = 1)(20),
    range = c(0,1), type = 'continuous',
    plg = list(cex = 0.8, pos = 'right', lwd = 1.5, tick = 'out'))
  contour(mth_m, levels = c(20, 26), add = TRUE, lwd = 3, col = c('blue','red'))


  # band_poly <- as.polygons(mth[[i]] >= 20 & mth[[i]] <= 26, dissolve = T)
  # band_poly <- as.polygons(mth_m >= 20 & mth_m <= 26, dissolve = T)
  # band_poly <- band_poly[band_poly[[1]] == 1]   # keep the TRUE area

  #  plot(mth_m, col = 'gray', legend = F, main = month.abb[i],
  #   ext = ext(-90, -80, 24.5, 31), xlab = 'Longitude', ylab = 'Latitude') 
  #   if(nrow(band_poly) > 0){
  #     plot(band_poly, add = T, col = adjustcolor("gray20", 0.5), border = NA)
  #     contour(mth_m, levels = c(20, 26), add = TRUE, lwd = 3, col = c('blue','red'))
  #   }
  
}
dev.off()
