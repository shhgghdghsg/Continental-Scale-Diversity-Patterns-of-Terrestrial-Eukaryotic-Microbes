library(vegan)
library(ggeffects)
library(cowplot)
library(lmerTest)
library(dplyr)
library(ggplot2)
library(multcomp)

# Loading data
source("read_data.r")

# Normalize relative abundance data
cdm <- decostand(cdm, "total")

#----------------- Calculate the alpha diversity index and evenness -----------------#

# Calculate the alpha diversity index and evenness
# Extract spatial and selected five climate factors to form a new data frame
df <- data.frame(peatland = climate$peatland,
                 top = meta$top,
                 S = specnumber(cdm), # Species richness S
                 D1 = exp(diversity(cdm)), # Exponential of Shannon diversity D1
                 E = diversity(cdm)/log(specnumber(cdm)), # Pielou evenness E
                 lats = climate$lats,
                 lons = climate$lons,
                 meanT = climate$meanT,
                 Iso  = climate$Iso,
                 seasonT = climate$seasonT,
                 annualP = climate$annualP,
                 seasonP = climate$seasonP)



#------------------------- Calculate beta diversity (1-CqN) -------------------------#

# Grouped by peatland ID (peatland), microhabitat (top)
df1 <- df |> group_by(peatland, top) |> summarize(n = n(),
                                                  S = mean(S), 
                                                  D1 = mean(D1),
                                                  E = mean(E),
                                                  lats = lats[1],
                                                  lons = lons[1],
                                                  meanT = meanT[1],
                                                  Iso = Iso[1],
                                                  seasonT = seasonT[1],
                                                  annualP = annualP[1],
                                                  seasonP = seasonP[1])

# After grouping, filter microhabitats with sample sizes greater than or equal to 3 to calculate beta diversity (1-CqN)
sm1 <- df1 |> filter(n >= 3) 

# Select rows by list of column values
sm1$id <- paste0(sm1$peatland, "/", sm1$top) |> factor() 
df$id.b <- paste0(df$peatland, "/", df$top) |> factor()

# Select the corresponding samples (microhabitats with sample sizes greater than or equal to 3)
cdm1 <- cdm[df$id.b %in% sm1$id,]
id1 <- df$id.b[df$id.b %in% sm1$id] |> factor() 


# Beta diversity (1-CqN) among samples inside microhabitat
# The order of q
q <- c(0, 1)

# Storing the value of beta diversity in a matrix CqN
CqN <- matrix(nrow = nlevels(id1), ncol = length(q))

# Process of calculating beta diversity (1-CqN) among samples inside microhabitat
for (ii in 1:nlevels(id1)) {
  N <- nrow(cdm1[id1 == levels(id1)[ii], ])
  da <- renyi(cdm1[id1 == levels(id1)[ii], ], scales = q, hill = T) |> colMeans()
  dg <- renyi(colSums(cdm1[id1 == levels(id1)[ii], ]), scales = q, hill = T)
  db <- dg/da
  ha <- diversity(cdm1[id1 == levels(id1)[ii], ]) |> exp() |> mean() |> log()
  hg <- diversity(colSums(cdm1[id1 == levels(id1)[ii], ]))
  
  CqN[ii,] <- 1 - (db^(1-q) - N^(1-q)) / (1 - N^(1-q)) # Chao et al. 2012: formula 12c
  CqN[ii,][q == 1] <- (hg - ha)/log(N)         # Chao et al. 2012: formula 13b
}

CqN <- data.frame(CqN)
names(CqN) <- c("C0N", "C1N")
CqN$id <- levels(id1)

# Combining beta diversity values and independent variable values
sm1 <- sm1 |> left_join(CqN, by = "id")


# plotting format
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


# Fig 2. Diversity metrics (S – species richness, D1 - exponential Shannon diversity index, E – Pielou evenness, 
# 1-C_0N and 1-C_1N: β-diversity) of testate amoeba communities in three microhabitat types. 
# The R2 values are based on linear mixed-effects models (LMMs). 
# Letters mark the significance of the pairwise tests among microhabitats (p < 0.05).

# Fig 2a (species richness)
fit <- lmer(S ~ top + (1|peatland), df)
anova(fit)
eq <- substitute( paste(italic(R)^2 == r2 ), list(r2 = format(MuMIn::r.squaredGLMM(fit)[1], digits = 2)))
eq <- c( as.character(as.expression(eq)))

tuk <- glht(fit, linfct = mcp(top = "Tukey"))
cd <- cld(tuk)$mcletters$Letters 

smm <- df |>
  group_by(top) |>
  summarise(max = max(S)) |>
  mutate(cld = cd)

ggplot(data = df) + 
  geom_boxplot(aes(x = top, y = S, fill = top), alpha = 0.65) +
  geom_text(data = smm, aes(x = top, y = max, label = cld), nudge_y = -10, nudge_x = 0.1, size = 7, show.legend = F) +
  annotate ("text", x = 0.6, y = 39, label = eq, hjust = 0, size = 6, parse = TRUE) +
  annotate ("text", x = 0.69, y = 36, label = "p < 0.001", hjust = 0, size = 6, parse = TRUE) +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  labs(x = "Microhabitat")+
  plot.theme 



# Fig 2b (exponential Shannon diversity index)
fit <- lmer(D1 ~ top + (1|peatland), df)
anova(fit)
eq <- substitute(paste(italic(R)^2 == r2 ), list(r2 = format(MuMIn::r.squaredGLMM(fit)[1], digits = 2)))
eq <- c( as.character(as.expression(eq)))

tuk <- glht(fit, linfct = mcp(top = "Tukey"))
cd <- cld(tuk)$mcletters$Letters 

smm <- df |>
  group_by(top) |>
  summarise(max = max(D1)) |>
  mutate(cld = cd)

ggplot(data = df) + 
  geom_boxplot(aes(x = top, y = D1, fill = top), alpha = 0.65) +
  geom_text(data = smm, aes(x = top, y = max, label = cld), nudge_y = -7, nudge_x = 0.1, size = 7, show.legend = F) +
  annotate ("text", x = 0.6, y = 22, label = eq, hjust = 0, size = 6, parse = TRUE) +
  annotate ("text", x = 0.69, y = 20.2, label = "p < 0.001", hjust = 0, size = 6, parse = TRUE) +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  labs(x = "Microhabitat", y = expression(D[1]))+
  plot.theme 



# Fig 2c (Pielou evenness)
fit <- lmer(E ~ top + (1|peatland), df)
anova(fit)
eq <- substitute(paste( italic(R)^2 == r2 ), list(r2 = format(MuMIn::r.squaredGLMM(fit)[1], digits = 2)))
eq <- c( as.character(as.expression(eq)))

tuk <- glht(fit, linfct = mcp(top = "Tukey"))
cd <- cld(tuk)$mcletters$Letters 

smm <- df |>
  group_by(top) |>
  summarise(max = max(E)) |>
  mutate(cld = cd)

smm$pos <- c(0,0.04,0.04)

ggplot(data = df) + 
  geom_boxplot(aes(x = top, y = E, fill = top), alpha = 0.65) +
  geom_text(data = smm, aes(x = top, y = max + pos, label = cld), nudge_y = -0.09, nudge_x = 0.1, size = 7, show.legend = F) +
  annotate ("text", x = 0.6, y = 1.1, label = eq, hjust = 0, size = 6, parse = TRUE) +
  annotate ("text", x = 0.69, y = 1.03, label = "p < 0.001", hjust = 0, size = 6, parse = TRUE) +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  labs(x = "Microhabitat")+
  plot.theme 



# Fig 2d (1-C_0N: β-diversity)
fit <- lmer(C0N ~ top + (1|peatland), sm1)
anova(fit)
eq <- substitute(paste(italic(R)^2 == r2 ), list(r2 = format(MuMIn::r.squaredGLMM(fit)[1], digits = 2)))
eq <- c(as.character(as.expression(eq)))

tuk <- glht(fit, linfct = mcp(top = "Tukey"))
cd <- cld(tuk)$mcletters$Letters 

smm <- sm1 |>
  group_by(top) |>
  summarise(max = max(C0N)) |>
  mutate(cld = cd)

smm$pos <- c(-0.1,-0.32,-0.18)

ggplot(data = sm1) + 
  geom_boxplot(aes(x = top, y = C0N, fill = top), alpha = 0.65) +
  geom_text(data = smm, aes(x = top, y = max + pos, label = cld), nudge_y = 0, nudge_x = 0.18, size = 7, show.legend = F)+
  annotate ("text", x = 0.6, y = 0.75, label = eq, hjust = 0, size = 6, parse = TRUE) +
  annotate ("text", x = 0.69, y = 0.7, label = "p == 0.056", hjust = 0, size = 6, parse = TRUE) +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  labs(x = "Microhabitat", y = expression(1-C["0N"]))+
  plot.theme



# Fig 2e (1-C_1N: β-diversity)
fit <- lmer(C1N ~ top + (1|peatland), sm1)
anova(fit)
eq <- substitute(paste(italic(R)^2 == r2 ), list(r2 = format(MuMIn::r.squaredGLMM(fit)[1], digits = 2)))
eq <- c( as.character(as.expression(eq)))

tuk <- glht(fit, linfct = mcp(top = "Tukey"))
cd <- cld(tuk)$mcletters$Letters 

smm <- sm1 |>
  group_by(top) |>
  summarise(max = max(C1N)) |>
  mutate(cld = cd)

smm$pos <- c(0.02,-0.02,-0.04)

ggplot(data = sm1) + 
  geom_boxplot(aes(x = top, y = C1N, fill = top), alpha = 0.65) +
  geom_text(data = smm, aes(x = top, y = max + pos, label = cld), nudge_y = -0.15, nudge_x = 0.15, size = 7, show.legend = F) +
  annotate ("text", x = 0.6, y = 0.75, label = eq, hjust = 0, size = 6, parse = TRUE) +
  annotate ("text", x = 0.69, y = 0.7, label = "p == 0.039", hjust = 0, size = 6, parse = TRUE) +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  labs(x = "Microhabitat", y = expression(1-C["1N"]))+
  plot.theme 




# Fig 3. The results of the linear mixed-effects models (LMMs) testing the effects of microhabitat, 
# spatial and climatic variables on the species richness (S) of Sphagnum-dwelling testate amoeba communities 
# only significant effects with p < 0.05 are shown

# Fig 3a
m <- lmer(S ~ lats * top + (1|peatland), df)
ef <- ggeffect(m, terms = c("lats", "top")) 
ef$group <- factor(ef$group, levels = c("hummock", "lawn", "hollow"))

ggplot() + 
  geom_line(data = ef, aes(x = x, y = predicted, color = group), size = 1.5)+
  geom_ribbon(data = ef, aes(ymin = conf.low, ymax = conf.high, x = x, fill = group), alpha = 0.2) +
  geom_point(data = df, aes(x = lats, y = S, color = top), size = 3, alpha = 0.5) +
  labs(y = "S", x = "Latitude") + 
  scale_size_area() +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  plot.theme +
  theme(legend.position=c(0.17,0.82))


# Fig 3b
m <- lmer(S ~ meanT * top + (1|peatland), df)
ef <- ggeffect(m, terms = c("meanT", "top")) 
ef$group <- factor(ef$group, levels = c("hummock", "lawn", "hollow"))

ggplot() + 
  geom_line(data = ef, aes(x = x, y = predicted, color = group), size = 1.5) +
  geom_ribbon(data = ef, aes(ymin = conf.low, ymax = conf.high, x = x, fill = group), alpha = 0.2) +
  geom_point(data = df, aes(x = meanT, y = S, color = top), size = 3, alpha = 0.5) +
  labs(y = "S", x = "Annual mean temperature") + 
  scale_size_area() +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  plot.theme 


# Fig 3c
m <- lmer(S ~ annualP + top + (top|peatland), df)
anova(m)
ef <- ggeffect(m, terms = "annualP") 

ggplot() + 
  geom_line(data = ef, aes(x = x, y = predicted), color = "#756bb1", size = 1.5) +
  geom_ribbon(data = ef, aes(ymin = conf.low, ymax = conf.high, x = x), fill = "#756bb1", alpha = 0.2) +
  geom_point(data = df, aes(x = annualP, y = S), color = "#756bb1", size = 3, alpha = 0.5) +
  labs(y = "S", x = "Annual precipitation") + 
  scale_size_area() +
  plot.theme 



# Fig 4. The results of the linear mixed-effects models (LMMs) testing the effects of microhabitat, 
# spatial and climatic variables on the exponential Shannon diversity index (D1) of Sphagnum-dwelling testate amoeba communities, 
# only significant effects with p < 0.05 are shown.

# Fig 4a
m <- lmer(D1 ~ lats * top + (1|peatland), df)
ef <- ggeffect(m, terms = c("lats", "top")) 
ef$group <- factor(ef$group, levels = c("hummock", "lawn", "hollow"))

ggplot() + 
  geom_line(data = ef, aes(x = x, y = predicted, color = group), size = 1.5)+
  geom_ribbon(data = ef, aes(ymin = conf.low, ymax = conf.high, x = x, fill = group), alpha = 0.2) +
  geom_point(data = df, aes(x = lats, y = D1, color = top), size = 3, alpha = 0.5) +
  labs(y = expression(D[1]), x = "Latitude") + 
  scale_size_area() +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  plot.theme 



# Fig 4b
m <- lmer(D1 ~ lons * top + (1|peatland), df)
ef <- ggeffect(m, terms = c("lons", "top")) 
ef$group <- factor(ef$group, levels = c("hummock", "lawn", "hollow"))
ggplot() + 
  geom_line(data = ef, aes(x = x, y = predicted, color = group), size = 1.5) +
  geom_ribbon(data = ef, aes(ymin = conf.low, ymax = conf.high, x = x, fill = group), alpha = 0.2) +
  geom_point(data = df, aes(x = lons, y = D1, color = top), size = 3, alpha = 0.5) +
  labs(y = expression(D[1]), x = "Longitude") + 
  scale_size_area() +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  plot.theme+
  theme(legend.position=c(0.8,0.9))



# Fig 4c
m <- lmer(D1 ~ meanT * top + (1|peatland), df)
ef <- ggeffect(m, terms = c("meanT", "top")) 
ef$group <- factor(ef$group, levels = c("hummock", "lawn", "hollow"))

ggplot() + 
  geom_line(data = ef, aes(x = x, y = predicted, color = group), size = 1.5) +
  geom_ribbon(data = ef, aes(ymin = conf.low, ymax = conf.high, x = x, fill = group), alpha = 0.2) +
  geom_point(data = df, aes(x = meanT, y = D1, color = top), size = 3, alpha = 0.5) +
  labs(y = expression(D[1]), x = "Annual mean temperature") + 
  scale_size_area() +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  plot.theme 



# The results of the linear mixed-effects models (LMMs) testing the effects of microhabitat, 
# spatial and climatic variables on Peilou’s species evenness (E) of Sphagnum-dwelling testate amoeba communities, 
# only significant effects with p < 0.05 are shown.

# Fig 5a
m <- lmer(E ~ lons * top + (1|peatland), df)
ef <- ggeffect(m, terms = c("lons", "top")) 
ef$group <- factor(ef$group, levels = c("hummock", "lawn", "hollow"))

ggplot() + 
  geom_line(data = ef, aes(x = x, y = predicted, color = group), size = 1.5) +
  geom_ribbon(data = ef, aes(ymin = conf.low, ymax = conf.high, x = x, fill = group), alpha = 0.2) +
  geom_point(data = df, aes(x = lons, y = E, color = top), size = 3, alpha = 0.5) +
  labs(y = "E", x = "Longitude") + 
  scale_size_area() +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  plot.theme +
  theme(legend.position=c(0.85,0.15))



# Fig 5b
m <- lmer(E ~ seasonT + top + (1|peatland), df)
ef <- ggeffect(m, terms = "seasonT") 

ggplot() + 
  geom_line(data = ef, aes(x = x, y = predicted), color = "#756bb1", size = 1.5) +
  geom_ribbon(data = ef, aes(ymin = conf.low, ymax = conf.high, x = x), fill = "#756bb1", alpha = 0.2) +
  geom_point(data = df, aes(x = seasonT, y = E),color = "#756bb1", size = 3, alpha = 0.5) +
  labs(y = "E", x = "Temperature seasonality") + 
  scale_size_area() +
  plot.theme 


# Fig 5c
m <- lmer(E ~ annualP + top + (1|peatland), df)
ef <- ggeffect(m, terms = "annualP") 

ggplot() + 
  geom_line(data = ef, aes(x = x, y = predicted), color = "#756bb1", size = 1.5) +
  geom_ribbon(data = ef, aes(ymin = conf.low, ymax = conf.high, x = x), fill = "#756bb1", alpha = 0.2) +
  geom_point(data = df, aes(x = annualP, y = E),color = "#756bb1", size = 3, alpha = 0.5) +
  labs(y = "E", x = "Annual precipitation") + 
  scale_size_area() +
  plot.theme 



# Fig 6. The results of the linear mixed-effects models (LMMs) testing the effects of microhabitat, 
# spatial and climatic variables on the zeroth and first order β-diversity (1-C_0N  and 1-C_1N) of 
# Sphagnum-dwelling testate amoeba communities among samples inside microhabitat 
# only significant effects with p < 0.05 are shown

# Fig 6a
m <- lmer(C0N ~ lons * top + (1|peatland), sm1)
ef <- ggeffect(m, terms = c("lons", "top")) 
ef$group <- factor(ef$group, levels = c("hummock", "lawn", "hollow"))

ggplot() + 
  geom_line(data = ef, aes(x = x, y = predicted, color = group), size = 1.5) +
  geom_ribbon(data = ef, aes(ymin = conf.low, ymax = conf.high, x = x, fill = group), alpha = 0.2) +
  geom_point(data = sm1, aes(x = lons, y = C0N, color = top), size = 3, alpha = 0.5) +
  labs(y = expression(1-C["0N"]), x = "Longitude") + 
  scale_size_area() +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  plot.theme +
  theme(legend.position=c(0.8,0.88))



# Fig 6b
m <- lmer(C0N ~ seasonP * top + (1|peatland), sm1)
ef <- ggeffect(m, terms = c("seasonP", "top")) 
ef$group <- factor(ef$group, levels = c("hummock", "lawn", "hollow"))

ggplot() + 
  geom_line(data = ef, aes(x = x, y = predicted, color = group), size = 1.5) +
  geom_ribbon(data = ef, aes(ymin = conf.low, ymax = conf.high, x = x, fill = group), alpha = 0.2) +
  geom_point(data = sm1, aes(x = seasonP, y = C0N, color = top), size = 3, alpha = 0.5) +
  labs(y = expression(1-C["0N"]), x = "Precipitation seasonality") + 
  scale_size_area() +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  plot.theme 




# Fig 6c
m <- lmer(C1N ~ lons * top + (1|peatland), sm1)
ef <- ggeffect(m, terms = c("lons", "top")) 
ef$group <- factor(ef$group, levels = c("hummock", "lawn", "hollow"))

ggplot() + 
  geom_line(data = ef, aes(x = x, y = predicted, color = group), size = 1.5) +
  geom_ribbon(data = ef, aes(ymin = conf.low, ymax = conf.high, x = x, fill = group), alpha = 0.2) +
  geom_point(data = sm1, aes(x = lons, y = C1N, color = top), size = 3, alpha = 0.5) +
  labs(y = expression(1-C["1N"]), x = "Longitude") + 
  scale_size_area() +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  plot.theme 


# Fig 6d
m <- lmer(C1N ~ seasonP * top + (1|peatland), sm1)
ef <- ggeffect(m, terms = c("seasonP", "top")) 
ef$group <- factor(ef$group, levels = c("hummock", "lawn", "hollow"))

ggplot() + 
  geom_line(data = ef, aes(x = x, y = predicted, color = group), size = 1.5) +
  geom_ribbon(data = ef, aes(ymin = conf.low, ymax = conf.high, x = x, fill = group), alpha = 0.2) +
  geom_point(data = sm1, aes(x = seasonP, y = C1N, color = top), size = 3, alpha = 0.5) +
  labs(y = expression(1-C["1N"]), x = "Precipitation seasonality") + 
  scale_size_area() +
  scale_color_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  scale_fill_manual(values = c("#E41A1C","#4DAF4A","#377EB8")) +
  plot.theme 


