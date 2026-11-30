setwd("D:/archivos de Raúl/R/biocrust_2/biocrust_2")

df <- read.csv("datos_biocrust.csv",
         sep=",",
         dec=",",
         header = T,
         row.names = 1)

head(df)

summary(df)

df$CON_CYA <- as.numeric(df$CON_CYA)
df$CON_LIC <- as.numeric(df$CON_LIC)
df$CON_MOS <- as.numeric(df$CON_MOS)
df$CON_BSC <- as.numeric(df$CON_BSC)
df$CYA_TCAP <- as.numeric(df$CYA_TCAP)

summary(df)

library(dplyr)
library(stringr)
library(ggplot2)
library(tidyr)

# Distributions of numeric indices
df %>%
  select(CON_CYA:CON_BSC, CYA_TCAP:MOS_TBSC) %>%
  pivot_longer(everything()) %>%
  ggplot(aes(value)) +
  geom_histogram(bins = 30) +
  facet_wrap(~name, scales = "free") +
  theme_bw()

# Exploracion con multivariados

library(vegan)
library(dplyr)
library(mvabund)   # for the model-based approach

con_vars <- c("CON_CYA", "CON_LIC", "CON_MOS", "CON_BSC")

# make sure they are numeric (summary showed character-type stats for some cols)
df[con_vars] <- lapply(df[con_vars], function(x) as.numeric(as.character(x)))

comm <- df[, con_vars]
colSums(is.na(comm))          # should be 0
summary(comm)                 # sanity check

# dissmilarity matrix

d_bc <- vegdist(comm, method = "bray")

summary(d_bc)

#permanova
con_vars <- c("CON_CYA", "CON_LIC", "CON_MOS", "CON_BSC")

# full model with interaction
adonis2(d_bc ~ sitio * forofito, data = df,
        permutations = 999, by = "terms")

# if interaction is ns, use additive model
adonis2(d_bc ~ sitio + forofito, data = df,
        permutations = 999, by = "terms")

# chekeo de homogeneidad

bd_s <- betadisper(d_bc, df$sitio);    permutest(bd_s, permutations = 999)
bd_f <- betadisper(d_bc, df$forofito); permutest(bd_f, permutations = 999)
# OBS: pareciera que la significancia del PERMANOVA se debe a una una dispersion inequitativa antes que a diferencia de centroides

#

set.seed(1)
nmds <- metaMDS(comm, distance = "bray", k = 2, trymax = 200)
nmds$stress                 # aim < 0.2; < 0.1 is good
stressplot(nmds)

# plot colored by sitio
plot(nmds, type = "n", main = "NMDS – CON_* counts")
points(nmds, display = "sites", pch = 21,
       bg = c("tomato","steelblue","gold")[as.numeric(factor(df$sitio))])
ordiellipse(nmds, df$sitio, kind = "sd", label = TRUE, col = 1:3)

# which variables drive the pattern?
ef <- envfit(nmds, comm, permutations = 999)
ef
plot(ef, p.max = 0.05)

