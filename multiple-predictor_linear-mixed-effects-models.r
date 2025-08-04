library(ggeffects)
library(emmeans)
library(lmerTest)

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


# Normalized climate variables
df[,8:12] <- scale(df[,8:12])
sm1[,9:13] <- scale(sm1[,9:13])


# Multiple-predictor models were built based on five climatic variables as potential predictors

#---------# Multiple-predictor model for Species richness S 
fit <- lmer(S ~ (meanT + Iso + seasonT + annualP + seasonP) * top + (1|peatland), df)

library(MuMIn)
options(na.action = 'na.fail')

fit_select <- dredge(fit)
head(fit_select)

#获取最好的模型（默认情况下选择第一个模型子集，即 AIC 值最小的）
fit_select1 <- summary(get.models(fit_select, 1)[[1]])
fit_select1

dredgeModel <- MuMIn::dredge(global.model = fit,
                             subset = ~ dc(meanT, Iso, seasonT, annualP, seasonP, top),
                             options(na.action = "na.fail") )

anova(dredgeModel)

# get the coefficient and the standard error result
fit_select1 <- summary(get.models(dredgeModel, 1)[[1]])
fit_select1

resultModel <- summary(object = MuMIn::model.avg(object = dredgeModel, subset = delta < 2))$coefmat.subset[c(-1), 1:2]
resultModel <- as.data.frame(resultModel)
resultModel <- resultModel[order(resultModel$Estimate), ]


# Parsimonious model for Species richness S 
bfit2 <- get_model(step(fit))

# Statistical results
summary(bfit2)
anova(bfit2)
MuMIn::r.squaredGLMM(bfit2)


# The following code has similar annotations as species richness
#---------# Multiple-predictor model for exponential of Shannon diversity D1
fit <- lmer(D1 ~ (meanT + Iso + seasonT + annualP + seasonP) * top + (1|peatland), df)
bfit2 <- get_model(step(fit))
summary(bfit2)
anova(bfit2)
MuMIn::r.squaredGLMM(bfit2)



#---------# Multiple-predictor model for exponential of Shannon diversity D1
fit <- lmer(E ~ (meanT + Iso + seasonT + annualP + seasonP) * top + (1|peatland), df)
bfit2 <- get_model(step(fit))
summary(bfit2)
anova(bfit2)
MuMIn::r.squaredGLMM(bfit2)



#---------# Multiple-predictor model for zeroth-order β-diversity 1-C0N
fit <- lmer(C0N ~ (meanT + Iso + seasonT + annualP + seasonP) * top + (1|peatland), sm1)
bfit2 <- get_model(step(fit))
summary(bfit2)
anova(bfit2)
MuMIn::r.squaredGLMM(bfit2)



#---------# Multiple-predictor model for first-order β-diversity 1-C0N
fit <- lmer(C1N ~ (meanT + Iso + seasonT + annualP + seasonP) * top + (1|peatland), sm1)
bfit2 <- get_model(step(fit))
summary(bfit2)
anova(bfit2)
MuMIn::r.squaredGLMM(bfit2)



