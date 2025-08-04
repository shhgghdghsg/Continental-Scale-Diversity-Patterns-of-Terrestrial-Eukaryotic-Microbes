library(dplyr)
library(vegan)
library(ggplot2)

# Loading data
source("read_data.r")

# Extract peatland name, microhabitat (top), spatial and selected five climate factors to form a new data frame
df <- data.frame(peatland = climate$peatland,
                 top = meta$top,
                 lons = climate$lons,
                 lats = climate$lats,
                 meanT = climate$meanT,
                 Iso  = climate$Iso,
                 seasonT = climate$seasonT,
                 annualP = climate$annualP,
                 seasonP = climate$seasonP
)

# Hllinger-transformed relative abundances
abu <- decostand(cdm, method = 'hellinger')

# Table 3. Redundancy analysis (RDA) based on Hellinger-transformed relative abundances of testate amoeba
# model 1: effect of microhabitat
m1 <- rda(abu ~ top + Condition(peatland), data = df)
anova(m1)
RsquareAdj(m1)

# model 2: effect of latitude, microhabitat and their interaction 
m2 <- rda(abu ~ lats * top, data = df)
anova(m2, by = "term")
RsquareAdj(m2)
performance::check_collinearity(m2)

# model 3: effect of longitude, microhabitat and their interaction 
m3 <- rda(abu ~ lons * top, data = df)
anova(m3, by = "term")
RsquareAdj(m3)

# model 4: effect of annual mean temperature, microhabitat and their interaction
m4 <- rda(abu ~ meanT * top, data = df)
anova(m4, by = "term")
RsquareAdj(m4)
performance::check_collinearity(m4)

# model 5: effect of isothermality, microhabitat and their interaction
m5 <- rda(abu ~ Iso * top, data = df)
anova(m5, by = "term")
RsquareAdj(m5)
performance::check_collinearity(m5)

# model 6: effect of annual precipitation, microhabitat and their interaction
m6 <- rda(abu ~ annualP * top, data = df)
anova(m6, by = "term")
RsquareAdj(m6)
performance::check_collinearity(m6)

# model 7: effect of precipitation seasonality, microhabitat and their interaction
m7 <- rda(abu ~ seasonP * top, data = df)
anova(m7, by = "term")
RsquareAdj(m7)

# model 8: effect of temperature seasonality, microhabitat and their interaction
m8 <- rda(abu ~ seasonT * top, data = df)
anova(m8, by = "term")
RsquareAdj(m8)

# model 9: effect of five climate variables, microhabitat and their interaction
m9 <- rda(abu~(meanT+Iso+seasonT+annualP+seasonP)*top, data = df)
anova(m9, by = "term")
RsquareAdj(m9)


# Extract the relative abundance data of the three microhabitats respectively
cdm.hu <- cdm[df$top == "hummock",]
cdm.la <- cdm[df$top == "lawn",]
cdm.ho <- cdm[df$top == "hollow",]

# Hllinger-transformed relative abundance data of the three microhabitats respectively
abu1 <- decostand(cdm.hu, method = 'hellinger')
abu2 <- decostand(cdm.la, method = 'hellinger')
abu3 <- decostand(cdm.ho, method = 'hellinger')

# Extract the corresponding environment variables of the three microhabitats respectively
df.hummock <- df |> filter(top == "hummock")
df.lawn <- df |> filter(top == "lawn")
df.hollow <- df |> filter(top == "hollow")

# RDA for five variables based on each microhabitat
rda1 <- rda(abu1~meanT+Iso+seasonT+annualP+seasonP, data = df.hummock)
rda2 <- rda(abu2~meanT+Iso+seasonT+annualP+seasonP, data = df.lawn)
rda3 <- rda(abu3~meanT+Iso+seasonT+annualP+seasonP, data = df.hollow)


# Use ordiR2step() to do forward selection procedure

# Model 10: the model after the forward selection procedure to all five selected climate variables only for hummock microhabitat
m10 <- ordiR2step(rda(abu1~1, df.hummock[5:9]), scope = formula(rda1), direction = 'forward', permutations = 999)
summary(m10)
RsquareAdj(m10)
anova(m10, by = "terms")


# Model 11: the model after the forward selection procedure to all five selected climate variables only for lawn microhabitat
m11 <- ordiR2step(rda(abu2~1, df.lawn[5:9]), scope = formula(rda2), direction = 'forward', permutations = 999)
summary(m11)
RsquareAdj(m11)
anova(m11, by = "terms")


# Model 12: the model after the forward selection procedure to all five selected climate variables only for hollow microhabitat
m12 <- ordiR2step(rda(abu3~1, df.hollow[5:9]), scope = formula(rda3), direction = 'forward', permutations = 999)
summary(m12)
RsquareAdj(m12)
anova(m12, by = "terms")

# Fig 7. The ordination biplots based on the redundancy analysis (RDA, Hellinger-transformed relative abundances) of Sphagnum-dwelling testate amoeba communities in three microhabitats.
# Black arrows represent ten species with the greatest contribution to the results of ordination (measured by the length of the arrow: square root of the sum of squares of the species RDA loadings). 
# Blue arrows show five climatic variables selected for the parsimonious model. 
# Abbreviations for the five climate variables: meanT - annual mean temperature; Iso - isothermality; annualP - annual precipitation; seasonP - precipitation seasonality; seasonT - temperature seasonality.
                                                                                     
#---------------------ordination plot for hummock-------------------------#
st.sc <- data.frame(scores(m10, choices = 1:2, display = "sites"))
sp.sc <- data.frame(scores(m10, choices = 1:2, display = "species"))
rd.env <- data.frame(scores(m10, choices = 1:2, display = "bp"))

#  ten species with the greatest contribution to the results of ordination 
# (measured by the length of the arrow: square root of the sum of squares of the species RDA loadings)
len <- sqrt(rowSums(sp.sc^2))
top <- order(len, decreasing = T)[1:10]
sp.sc.top <- data.frame(sp.sc[top, ])
sp.sc.top$name <- gsub('\\.', ' ', row.names(sp.sc.top))

# Drawing Format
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

# Adjust the position of species names in the figure
sp.sc.top$pos1 <- c(0,-0.03,0,0,0.12,-0.12,-0.19,-0.13,-0.14,-0.09)
sp.sc.top$pos2 <- c(0.05,-0.05,-0.05,0.05,0,0,0.05,0,0.02,0.04)

# Adjust the position of five selected climate variables in the figure
rd.env$xp <- c(0,0.065,0.01,0,0) 
rd.env$yp <- c(-0.05,-0.01,-0.05,-0.05,0.05)

# Fig 7a
p <- ggplot(st.sc, aes(x = RDA1*(-1), y = RDA2)) +
  geom_point(color = "#E41A1C", size = 4, alpha = 1) +
  geom_hline(yintercept = 0,lty=2,col="black")+ 
  geom_vline(xintercept = 0,lty=2,col="black")+
  geom_segment(data = rd.env, aes(x = 0, y = 0, xend = RDA1*(-1),yend = RDA2), arrow = arrow(angle = 22.5,length = unit(0.2,"cm"),type="closed"), size = 0.7, color = 'blue')+
  geom_segment(data=sp.sc.top,aes(x=0,y=0,xend=RDA1*(-1),yend=RDA2),arrow = arrow(angle = 22.5,length = unit(0.2,"cm"),type="closed"),linetype=1,size=0.6,color="black")+
  annotate('text', x = rd.env$RDA1*(-1) + rd.env$xp, y = rd.env$RDA2 + rd.env$yp, label = row.names(rd.env), color="blue", size = 7)+
  annotate('text', x = sp.sc.top$RDA1*(-1) + sp.sc.top$pos1, y = sp.sc.top$RDA2 + sp.sc.top$pos2, label = sp.sc.top$name, color="black", size = 7)+
  labs(x = "RDA1(4.8%)", y = "RDA2(3.3%)")+
  plot.theme 

p

ggsave(p, filename = "./figs/rda-hummock.png", width = 15, height = 10, dpi = 600)


# The following code comments are similar to hummock


#---------------------ordination for lawn-------------------------#
st.sc <- data.frame(scores(m11, choices = 1:2, display = "sites"))
sp.sc <- data.frame(scores(m11, choices = 1:2, display = "species"))
rd.env <- data.frame(scores(m11, choices = 1:2, display = "bp"))

len <- sqrt(rowSums(sp.sc^2))
top <- order(len, decreasing = T)[1:10]
sp.sc.top <- data.frame(sp.sc[top, ])


sp.sc.top$pos1 <- c(0.12,0,-0.09,0.23,0, 0.19,0.09,-0.13,0.1,-0.02)
sp.sc.top$pos2 <- c(0,-0.03,-0.02,-0.02,-0.03, -0.01,0.02,0,-0.02,0.03)

rd.env$xp <- c(0,0,0,0.07,0) 
rd.env$yp <- c(0.03,-0.03,0.03,0,-0.03)

# Fig 7b
p <- ggplot(st.sc, aes(x = RDA1, y = RDA2)) +
  geom_point(color = "#4DAF4A", size = 4, alpha = 1) +
  geom_hline(yintercept = 0,lty=2,col="black")+ 
  geom_vline(xintercept = 0,lty=2,col="black")+
  geom_segment(data = rd.env, aes(x = 0, y = 0, xend = RDA1,yend = RDA2), arrow = arrow(angle = 22.5,length = unit(0.2,"cm"),type="closed"), size = 0.7, color = 'blue')+
  geom_segment(data=sp.sc.top,aes(x=0,y=0,xend=RDA1,yend=RDA2),arrow = arrow(angle = 22.5,length = unit(0.2,"cm"),type="closed"),linetype=1,size=0.6,color="black")+
  annotate('text', x = rd.env$RDA1 + rd.env$xp, y = rd.env$RDA2 + rd.env$yp, label = row.names(rd.env), color="blue", size = 7)+
  annotate('text', x = sp.sc.top$RDA1 + sp.sc.top$pos1, y = sp.sc.top$RDA2 + sp.sc.top$pos2, label = row.names(sp.sc.top), color="black", size = 7)+
  labs(x = "RDA1(5.8%)", y = "RDA2(3.3%)")+
  plot.theme

p


#---------------------ordination for hollow-------------------------#
st.sc <- data.frame(scores(m12, choices = 1:2, display = "sites"))
sp.sc <- data.frame(scores(m12, choices = 1:2, display = "species"))
rd.env <- data.frame(scores(m12, choices = 1:2, display = "bp"))

len <- sqrt(rowSums(sp.sc^2))
top <- order(len, decreasing = T)[1:10]
sp.sc.top <- data.frame(sp.sc[top, ])


sp.sc.top$pos1 <- c(0.02,-0.09,0.12,-0.14,-0.09, 0.06,0,0.05,0.13,0.09)
sp.sc.top$pos2 <- c(-0.05,-0.03,0,0.01,0.03, -0.04,0.03,-0.04,0,0.03)

rd.env$xp <- c(0,0,0.08,0,-0.02) 
rd.env$yp <- c(0.04,-0.03,0,0.03,-0.04)

# Fig 7c
p <- ggplot(st.sc, aes(x = RDA1, y = RDA2)) +
  geom_point(color = "#377EB8", size = 4, alpha = 1) +
  geom_hline(yintercept = 0,lty=2,col="black")+ 
  geom_vline(xintercept = 0,lty=2,col="black")+
  geom_segment(data = rd.env, aes(x = 0, y = 0, xend = RDA1,yend = RDA2), arrow = arrow(angle = 22.5,length = unit(0.2,"cm"),type="closed"), size = 0.7, color = 'blue')+
  geom_segment(data=sp.sc.top,aes(x=0,y=0,xend=RDA1,yend=RDA2),arrow = arrow(angle = 22.5,length = unit(0.2,"cm"),type="closed"),linetype=1,size=0.6,color="black")+
  annotate('text', x = rd.env$RDA1 + rd.env$xp, y = rd.env$RDA2 + rd.env$yp, label = row.names(rd.env), color="blue", size = 7)+
  annotate('text', x = sp.sc.top$RDA1 + sp.sc.top$pos1, y = sp.sc.top$RDA2 + sp.sc.top$pos2, label = row.names(sp.sc.top), color="black", size = 7)+
  labs(x = "RDA1(6.6%)", y = "RDA2(3.5%)") +
  plot.theme

p


