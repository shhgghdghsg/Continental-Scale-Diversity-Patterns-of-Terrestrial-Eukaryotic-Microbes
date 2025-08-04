library(raster)
library(sp)
library(dplyr)

#------------------ Extract 19 climate variables from worldclim ------------------# 

r <- getData("worldclim",var="bio",res=10)

# 'tmin', 'tmax', 'prec' and 'bio'
# Bio 1 and Bio12 are mean anual temperature and anual precipitation
r <- r[[c(1:19)]]
names(r) <- c("Annual mean temperature","Mean diurnal range","Isothermality","Temperature seasonality","Max temperature of warmest month",
              "Min temperature of coldest month","Temperature annual range","Mean temperature of wettest quarter","Mean temperature of driest quarter",
              "Mean temperature of warmest quarter","Mean temperature of coldest quarter","Annual precipitation","Precipitation of wettest month",
              "Precipitation of driest month","Precipitation seasonality","Precipitation of wettest quarter","Precipitation of driest quarter",
              "Precipitation of warmest quarter","Precipitation of coldest quarter")

# Loading latitude and longitude information
source("data_load.R")

longlat <- meta[, c(6,5)]
points <- SpatialPoints(longlat, proj4string = r@crs)
values <- raster::extract(r, points)

df <- cbind.data.frame(meta$sampleID, meta$peatland, meta$region, coordinates(points), values)
names(df) <- c("sampleID","peatland","region","longitude","latitude","Annual mean temperature","Mean diurnal range","Isothermality","Temperature seasonality","Max temperature of warmest month",
               "Min temperature of coldest month","Temperature annual range","Mean temperature of wettest quarter","Mean temperature of driest quarter",
               "Mean temperature of warmest quarter","Mean temperature of coldest quarter","Annual precipitation","Precipitation of wettest month",
               "Precipitation of driest month","Precipitation seasonality","Precipitation of wettest quarter","Precipitation of driest quarter",
               "Precipitation of warmest quarter","Precipitation of coldest quarter")

df[,c(6:7,10:16)] <- df[,c(6:7,10:16)] / 10
df[,9] <- df[,9] / 100



#------------------ Extract Potential Evapotranspiration and Aridity Index from Version 3 of the Global Aridity Index and Potential Evapotranspiration Database ------------------# 

str_name <-'./Global-AI_ET0_v3_annual/et0_v3_yr.tif' 
r1 <- raster(str_name)

str_name <-'./Global-AI_ET0_v3_annual/ai_v3_yr.tif' 
r2 <- raster(str_name)


# Extract Potential Evapotranspiration (ET0)
points <- SpatialPoints(longlat, proj4string = r1@crs)
ET0 <- raster::extract(r1, points)


# Extract Aridity Index (AI) 
points <- SpatialPoints(longlat, proj4string = r2@crs)
AI <- raster::extract(r2, points)



#------------------ Calculate Marsz Oceanity Index and Conrad-Pollak Continentality Index ------------------# 

# Extraction of average maximum temperature for 12 months 
tmax <- raster::getData(name = 'worldclim', var = 'tmax', res = 10)
names(tmax) <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
tmax <- tmax/10

# Extraction of average minimum temperature for 12 months 
tmin <- raster::getData(name = 'worldclim', var = 'tmin', res = 10)
names(tmin) <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
tmin <- tmin/10


# average maximum temperature for 12 months 
points <- SpatialPoints(longlat, proj4string = tmax@crs)
maxT <- raster::extract(tmax, points)

# mean temperature of the warmest month 
warmMT <- apply(maxT, 1, max)

# average minimum temperature for 12 months 
points <- SpatialPoints(longlat, proj4string = tmin@crs)
minT <- raster::extract(tmin, points)

# mean temperature of the coldest month 
coldMT <- apply(minT, 1, min)

# Conrad-Pollak Continentality Index
CCI <- (1.7 * (warmMT - coldMT)) / (sin(longlat$latitude + 10)) - 14.0

# Marsz Oceanity Index
MOI <- (0.731 * longlat$latitude + 1.767) / (warmMT - coldMT) 

climate <- cbind(df, AI, ET0, MOI, CCI)
names(climate)[25:28] <- c("Aridity Index","Potential Evapotranspiration","Marsz Oceanity Index","Conrad-Pollak Continentality Index")

write.csv(climate,"climate.csv")


