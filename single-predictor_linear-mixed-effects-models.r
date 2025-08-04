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


# df1 <- data.frame(peatland = climate$peatland,
#                  top = meta$top,
#                  S = specnumber(cdm), # Species richness S
#                  D1 = exp(diversity(cdm)), # Exponential of Shannon diversity D1
#                  E = diversity(cdm)/log(specnumber(cdm)))
# 
# sm <- cbind(df1[,3],climate[,6:28])
# names(sm)[1] <- "S"
# 
# library(collinear)
# 
# selected_predictors <- collinear(
#   df = sm,
#   response = "S",
#   preference_order = NULL,
#   max_cor = 0.7,
#   max_vif = 5
# )
# 
# #### 查看这些变量各自的VIF值
# selected_predictors_vif <- vif_df(
#   df = sm,
#   response = "S",
#   predictors = selected_predictors
# )
# 
# ### 查看结果
# selected_predictors_vif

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


# Filter out the names of independent variables
var <- names(df[,6:12])

# Functions for obtaining various statistical results of single-predictor linear mixed-effects models (LMMs) testing the effects of spatial and climatic variables 
mixed.an <- function(index, data) {
  p <- matrix(nrow = length(var), ncol = 3)
  r2 <- vector(length = length(var))
  slope <- c()
  lower.CL <- matrix(nrow = length(var), ncol = 3)
  upper.CL <- matrix(nrow = length(var), ncol = 3)
  p.pair <- matrix(nrow = length(var), ncol = 3)
  
  for (ii in 1:length(var)) {
    str <- paste0("fit <- lmer(", index, " ~ ",var[ii]," * top + (top|peatland), data = ", data, ")") 
    eval(parse(text=str))
    p[ii,1:3] <- anova(fit)$`Pr(>F)`
    r2[ii] <- MuMIn::r.squaredGLMM(fit)[1]
    slope[ii] <- data.frame(emtrends(fit, "top", var = var[ii]))[2]
    lower.CL[ii,1:3] <- data.frame(emtrends(fit, "top", var = var[ii]))$lower.CL
    upper.CL[ii,1:3] <- data.frame(emtrends(fit, "top", var = var[ii]))$upper.CL
    p.pair[ii,1:3] <- data.frame(emtrends(fit, "top", var = var[ii]) |> pairs())$p.value #"hummock - lawn","hummock - hollow","lawn - hollow" 
  }
  
  p <- data.frame(p)
  names(p) <- c("vars","top","var:top")
  r2 <- data.frame(r2)
  
  slope1 <- rbind.data.frame(slope[[1]],slope[[2]],slope[[3]],slope[[4]],slope[[5]],slope[[6]],slope[[7]])
  names(slope1) <- c("hummock.s","lawn.s","hollow.s")
  
  CL <- data.frame(cbind(lower.CL[,1], upper.CL[,1],lower.CL[,2], upper.CL[,2],lower.CL[,3], upper.CL[,3]))
  names(CL) <- c("hummock.l","hummock.u","lawn.l", "lawn.u", "hollow.l", "hollow.u")
  CL$hummock.sig <- ifelse(CL$hummock.l*CL$hummock.u > 0, "yes", "no")
  CL$lawn.sig <- ifelse(CL$lawn.l*CL$lawn.u > 0, "yes", "no")
  CL$hollow.sig <- ifelse(CL$hollow.l*CL$hollow.u > 0, "yes", "no")
  
  p.pair <- data.frame(p.pair)
  names(p.pair) <- c("hummock-lawn","hummock-hollow","lawn-hollow")
  
  out <- cbind(p,r2,slope1,CL,p.pair)
  row.names(out) <- var
  
  return(out)
}


# Use the function to get the statistical results in Table 2
# Species richness S
res.S <- mixed.an("S", "df")

# Exponential of Shannon diversity D1 
res.D1 <- mixed.an("D1", "df")

# Pielou evenness E 
res.E <- mixed.an("E", "df")

# Zeroth-order β-diversity 1-C0N
res.C0N <- mixed.an("C0N", "sm1")

# First-order β-diversity 1-C1N 
res.C1N <- mixed.an("C1N", "sm1")

# The statistical results in Table 2 are extracted from the above data frame



# When regression coefficients for three microhabitats are reported when interaction with microhabitat is insignificant
# Perform single regression coefficient (when the predictor effect is significant)

# For species richness S
fit <- lmer(S ~ Iso + top + (1|peatland), df)
anova(fit)
summary(fit)
MuMIn::r.squaredGLMM(fit)[1]


fit <- lmer(S ~ seasonT + top + (1|peatland), df)
anova(fit)
summary(fit)
MuMIn::r.squaredGLMM(fit)[1]


fit <- lmer(S ~ annualP + top + (1|peatland), df)
anova(fit)
summary(fit)
MuMIn::r.squaredGLMM(fit)[1]


# For Pielou evenness E 
fit <- lmer(E ~ seasonT + top + (1|peatland), df)
anova(fit)
summary(fit)
MuMIn::r.squaredGLMM(fit)[1]

fit <- lmer(E ~ annualP + top + (1|peatland), df)
anova(fit)
summary(fit)
MuMIn::r.squaredGLMM(fit)[1]


