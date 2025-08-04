library(dplyr)
library(vegan)

# Loading climate factors
climate <- read.csv("raw.data/climate_data.csv")
climate$peatland <- factor(climate$peatland)

# Loading the relative abundance data 
data <- read.csv("raw.data/abundance_data.csv")

# Relative abundance data 
cdm <- data[,3:242]

# sampleID, microhabitat (top)
meta <- data[,1:2]
meta$microhabitat <- factor(meta$microhabitat, levels = c("hummock","lawn","hollow"))
names(meta)[2] <- "top"

# Simplify the name of factors
names(climate)[4:28] <- c("lons","lats","meanT","meanR","Iso","seasonT","maxT","minT",
                          "rangeT","wetQT","driestQT","warmQT","coldQT","annualP",
                          "wetP","driestP","seasonP","wetQP","driestQP","warmQP",
                          "coldQP","AI","ET0","MOI","CCI")

climate <- cbind(meta$top, climate)
names(climate)[1] <- "top"

# check VIF for all climate factors
sort(HH::vif(climate[,6:28]), decreasing = T)

# check VIF the selected five climate factors
sort(HH::vif(climate[,c(6,8:9,17,20)], decreasing = T))
# sort(HH::vif(climate[,c(1,7,9:10,18,21)], decreasing = T))

rm(data)
