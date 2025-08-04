library(dplyr)
library(vegan)
library(ggvenn)
library(ggplot2)

# Loading data
source("read_data.r")

# Extract spatial and climate factors to form a new data frame
df <- data.frame(lats = climate$lats,
                 lons = climate$lons,
                 meanT = climate$meanT,
                 annualP = climate$annualP)

# Drawing format
plot.theme = theme(plot.title=element_text(size=20, color="black", family  = "sans", face= "bold",vjust=0.5,hjust=0.5),
                   axis.line=element_line(size=.5, colour="black"),
                   axis.ticks=element_line(color="black"),
                   axis.text= element_text(size=18, color="black", family  = "sans", vjust=0.5, hjust=0.5),
                   axis.title = element_text(size=20, color="black", family  = "sans",face= "bold", vjust=0.5, hjust=0.5),
                   legend.position="none",
                   legend.background=element_blank(),
                   legend.key=element_blank(),
                   legend.text = element_text(colour = 'black', size = 20,  family  = "sans",face = 'bold'),
                   legend.title=element_blank(),
                   panel.background=element_blank(),
                   panel.grid.major=element_blank(),
                   panel.grid.minor=element_blank()  ) 


# Supporting Fig1. Annual mean temperature and annual precipitation in relation to latitude and longitude.

# Supporting Fig1a
ggplot(df, aes(x = lats, y = meanT)) +
  geom_point(alpha = 0.5, shape = 21, size = 3, fill = "#d8b365")+
  labs(y = "Annual mean temperature", x = "Latitude") + 
  scale_size_area()+
  plot.theme

# Supporting Fig1b
ggplot(df, aes(x = lons, y = meanT)) +
  geom_point(alpha = 0.5, shape = 21, size = 3, fill = "#d8b365")+
  labs(y = "Annual mean temperature", x = "Longitude") + 
  scale_size_area()+
  plot.theme

# Supporting Fig1c
ggplot(df, aes(x = lats, y = annualP)) +
  geom_point(alpha = 0.5, shape = 21, size = 3, fill = "#1f78b4")+
  labs(y = "Annual precipitation", x = "Latitude") + 
  scale_size_area()+
  plot.theme

# Supporting Fig1d
ggplot(df, aes(x = lons, y = annualP)) +
  geom_point(alpha = 0.5, shape = 21, size = 3, fill = "#1f78b4")+
  labs(y = "Annual precipitation", x = "Longitude") + 
  scale_size_area()+
  plot.theme



# Total number of species
ncol(cdm)

# The number of species in three microhabitats respectively
specnumber(colSums(cdm[meta$top=="hummock",]))
specnumber(colSums(cdm[meta$top=="lawn",]))
specnumber(colSums(cdm[meta$top=="hollow",]))

# Extract the names of species in the hummock microhabitat to facilitate drawing graphic
cdm1 <- cdm[meta$top=="hummock",]
cdm1 <- cdm1[rowSums(cdm1) > 0, colSums(cdm1) > 0]
n1 <- names(cdm1)

# Extract the names of species in the lawn microhabitat to facilitate drawing graphic
cdm2 <- cdm[meta$top=="lawn",]
cdm2 <- cdm2[rowSums(cdm2) > 0, colSums(cdm2) > 0]
n2 <- names(cdm2)

# Extract the names of species in the hollow microhabitat to facilitate drawing graphic
cdm3 <- cdm[meta$top=="hollow",]
cdm3 <- cdm3[rowSums(cdm3) > 0, colSums(cdm3) > 0]
n3 <- names(cdm3)


# Supporting Fig2. Venn diagram which shows the number of species and the proportion to total species in three microhabitats (hummock, lawn, hollow).
set.seed(123)
x <- list(Hummock = n1, Lawn = n2, Hollow = n3)

ggvenn(x, fill_color = c("#E41A1C","#4DAF4A","#377EB8"), stroke_size = 0.7, set_name_size = 4)



