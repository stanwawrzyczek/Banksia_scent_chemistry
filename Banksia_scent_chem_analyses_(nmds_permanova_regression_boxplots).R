### BANSKIA SCENT CHEM ANALYSES

library(chemodiv) # 0.1.3
library(ggplot2) # 3.3.6
library(gridExtra) # 2.3
library(vegan) # 2.6-2
library(tidyr) # 1.2.0
library(ggraph) # 2.0.6
library(dplyr)
library(tidyverse)
library(glmmTMB)
library(emmeans)
library(readxl)
library(viridis)


setwd("C:/Users/swawrzyczek/Downloads")

setwd('C:/Users/swawrzyczek/OneDrive - LA TROBE UNIVERSITY/!Dryandra PhD/Data analyses/Dryandra_PhD/scent_chemistry')


BanksiaData <- read_xlsx("Banksia-scent_names_sqrt9-2-(4-7).xlsx") #overnight samples only 
str(BanksiaData)

## Remove two compounds that were also in the leaves and are known herbivore response volatiles
BanksiaData$`Methyl salicylate`[BanksiaData$`Methyl salicylate` > 0] <- 0
BanksiaData$`3-Hexen-1-yl acetate`[BanksiaData$`3-Hexen-1-yl acetate` > 0] <- 0


## indicspecies

install.packages("indicspecies")
library(indicspecies)

str(BanksiaData)
list(BanksiaData$Species)


groups1 <- c(rep(1,6), rep(2,21), rep(1,24))  #group by highest mice visits (change the values to match different possible groupings - this selects rows of data in order they appear in the data file)
str(groups1)

indval1 <- multipatt(BanksiaData[,-1], groups1, control = how(nperm=999)) 
summary(indval1)


unique(BanksiaData$Species)
species_order <- c("B. kippistiana", "B. sessilis", "B. splendida", "B. menziesii", "B. nobilis", "B. sphaerocarpa",
                   "B. catoglypta", "B. shuttleworthiana", "B. subulata")

species_order

BanksiaData$Species <- ordered(BanksiaData$Species, levels = species_order)
str(BanksiaData)
head(BanksiaData[,1:10])

boxplot(`(E)-β-Ocimene` ~ Species, data = BanksiaData)
boxplot(`2-Methyl-1-nitrobutane` ~ Species, data = BanksiaData)
boxplot(`3-Methyl-1-nitrobutane` ~ Species, data = BanksiaData)
BanksiaDataTIC <- mutate(BanksiaData, TIC = rowSums(BanksiaData[2:104]))
hist(BanksiaDataTIC$TIC)
boxplot(TIC ~ Species, data = BanksiaDataTIC)
summary(aov(TIC ~ Species, BanksiaDataTIC))

#Chemodiv - explore diversity and analyse scent richness: 


# Making proportional data
BanksiaDataProp <- cbind(BanksiaData[,1], BanksiaData[2:ncol(BanksiaData)]/
                           rowSums(BanksiaData[2:ncol(BanksiaData)]))## standardise to sample total

colnames(BanksiaDataProp)[1] <- "Group"

str(BanksiaDataProp)


BanksiaComps <- read_xlsx("Banksia-comps_full_names9-2(4-7).xlsx") # Compound RTs with SMILES and Inchikeys based on NIST matches
BanksiaComps 

#Check if data formatted correctly
chemoDivCheck(BanksiaDataProp[,2:ncol(BanksiaData)], BanksiaComps)

quickChemoDiv(sampleData = BanksiaDataProp[,2:ncol(BanksiaDataProp)], 
              compoundData = BanksiaComps, groupData = BanksiaDataProp$Group,
              outputType = "plots")


BanksiaNpc <- NPCTable(compoundData = BanksiaComps)

BanksiaCompDis <- compDis(compoundData = BanksiaComps,
                          type = "PubChemFingerprint",
                          unknownCompoundsMean = TRUE)
BanksiaDiv <- calcDiv(sampleData = BanksiaDataProp[,2:ncol(BanksiaDataProp)],
                      compDisMat = BanksiaCompDis$fingerDisMat,
                      type = "FuncHillDiv")
BanksiaDivProf <- calcDivProf(sampleData = BanksiaDataProp[,2:ncol(BanksiaDataProp)],
                              compDisMat = BanksiaCompDis$fingerDisMat,
                              type = "FuncHillDiv")
BanksiaSampDis <- sampDis(sampleData = BanksiaDataProp[,2:ncol(BanksiaDataProp)],
                          compDisMat = BanksiaCompDis$fingerDisMat,
                          type = "GenUniFrac")
BanksiaNetwork <- molNet(compDisMat = BanksiaCompDis$fingerDisMat,
                         npcTable = BanksiaNpc,
                         cutOff = 0.75)

chemoDivPlot(compDisMat = BanksiaCompDis$fingerDisMat,
             divData = BanksiaDiv,
             divProfData = BanksiaDivProf,
             sampDisMat = BanksiaSampDis$GenUniFrac,
             groupData = BanksiaDataProp$Group) # Figure 4

str(BanksiaDataProp)
str(BanksiaDivProf)
head(BanksiaDiv)

molNetPlot(sampleData = BanksiaDataProp[,2:ncol(BanksiaDataProp)],
           networkObject = BanksiaNetwork$networkObject,
           npcTable = BanksiaNpc,
           groupData = BanksiaDataProp$Group) # Figure 5

str(BanksiaData)

# Calculating mean number of compounds for each species
BanksiaDiv_q0 <- calcDiv(sampleData = BanksiaDataProp[,2:ncol(BanksiaDataProp)],
                         type = "HillDiv",
                         q = 0)

tapply(BanksiaDiv_q0$HillDiv, BanksiaDataProp$Group, mean)

str(BanksiaDiv)

#Test for pairwise differences in FuncHillDiv between species 

library(glmmTMB)
library(emmeans)


colnames(BanksiaDataProp)[1] <- "Species"


BanksiaDiv_spp1 <- tibble(Species = BanksiaDataProp$Species, #or $Group
                         FuncHillDiv = BanksiaDiv$FuncHillDiv, 
                         Richness = BanksiaDiv_q0$HillDiv)
BanksiaDiv_spp1


par(mfrow = c(1,1))
boxplot(Richness ~ Species, data = BanksiaDiv_spp)
write.csv(BanksiaDiv_spp, file = "Banksia_scent_div.csv", row.names = FALSE) #export the results to csv

BanksiaDiv_spp <- read.csv("Banksia_scent_div.csv", row.names = FALSE)


hist(BanksiaDiv_spp$Richness) 

model1 <- glmmTMB(Richness ~ Species,
                  family = poisson(link = "log"),
                  data = BanksiaDiv_spp) 
summary(model1)

model1 <- glmmTMB(Richness ~ Species,
                  family = gaussian(),
                  data = BanksiaDiv_spp) 
summary(model1)


model2 <- glmmTMB(Richness ~ Species,
                  family = nbinom2(),
                  data = BanksiaDiv_spp) 
summary(model2)

res <- anova(model1, model2)
res

emm <- emmeans(model2, ~ Species, type = "response")
pairs(emm, adjust = "Tukey")
pairs(emm, adjust = "none")


library(ggplot2)
library(viridis)


plasma9 <- viridis(option = "plasma", (9))
plasma9


head(BanksiaDiv_spp)
BanksiaDiv_spp$Species <- ordered(BanksiaDiv_spp$Species, levels = species_order)

# Create the boxplot for compound richness
ggplot(BanksiaDiv_spp, aes(x = Species, y = Richness, fill = Species)) +
  geom_boxplot() +
  geom_point(position = position_jitter(height = 0.0, width = 0.0), shape = 21, size = 4, alpha = 0.5) +  # Add data point
  scale_fill_viridis(discrete = TRUE, option = "plasma") +  # Use viridis scale
  theme_classic() +
  theme(legend.position = "none")+
  theme(axis.text.x = element_text(color = "black", size = 16, angle = 45, vjust = 1, hjust = 1)) +
  theme(axis.text.y = element_text(size = 16, color = "black"),
        axis.title.y = element_text(size = 18))+
  labs(x = "", y = "Number of compounds", size = 18)+
  coord_cartesian(ylim = c(1.4, max(BanksiaDiv_spp$Richness)))



# Create the boxplot for compound richness - flipped
plot1 <- ggplot(BanksiaDiv_spp, aes(x = Species, y = Richness, fill = Species)) +
  geom_boxplot() +
  geom_point(position = position_jitter(height = 0.1, width = 0.05), shape = 21, size = 4, alpha = 0.5) +  # Add data point
  scale_fill_viridis(discrete = TRUE, option = "plasma") +  # Use viridis scale
  theme_classic() +
  theme(legend.position = "none")+
  theme(axis.text.x = element_text(color = "black", size = 18)) +
  theme(axis.text.y = element_text(size = 16, color = "black",face = "italic"),
        axis.title.y = element_text(size = 18))+
  labs(x = "", y = "# compounds in floral blend")+
  coord_cartesian(ylim = c(1.4, max(BanksiaDiv_spp$Richness)))
plot1+ coord_flip()+
  labs(y = "# compounds in scent blend")+
  theme(axis.text.x = element_text(color = "black", size = 16)) 

plot1



#NMDS manually in vegan:

#Use BanksiaDataProp and BanksiaData to generate two ordinations to compare 


#first proportional data: 

library(viridis)
library(vegan)
library(readxl)

colnames(BanksiaDataProp)[1] <- "Species" 
str(BanksiaDataProp)

str(BanksiaDataProp)
boxplot(`(E)-β-Ocimene` ~ Species, data = BanksiaDataProp)

set.seed(123)

banksia.spp_distmat <-  vegdist(BanksiaDataProp[2:104], method = "bray")

banksia.spp_distmat <- as.matrix(banksia.spp_distmat, labels = T)

banksia_nmds <- metaMDS(banksia.spp_distmat,
                        k = 9,
                        maxit = 999, 
                        noshare = TRUE, autotransform = TRUE, # if TRUE performs Wiscouncin double standardisation - it's already transformed so this won't do much anyway
                        trymax = 500,
                        wascores = TRUE) # distance = "jaccard",is an alternative to 'bray'

# Shepards test/goodness of fit
goodness(banksia_nmds) # Produces a results of test statistics for goodness of fit for each point
stressplot(banksia_nmds) # Produces a Shepards diagram

# Plotting points in ordination space
par(mfrow=c(1,1))

plot(banksia_nmds, "sites")   # Produces distance 
orditorp(banksia_nmds, "sites")  


colvec <- viridis(option = "plasma", (9))

sppscores(banksia_nmds) <- banksia.spp_distmat

#simple plot
plot(banksia_nmds, display = "sites")
ordiellipse(banksia_nmds,group=BanksiaData$Species,draw="polygon",col=colvec, label=T)

#plot points with color scheme
plot(banksia_nmds, display = "sites", type = "n") # type = "n" prevents plotting points initially

points(banksia_nmds, display = "sites", pch = 19, cex = 2, col = colvec[BanksiaDataProp$Species]) # Use colvec with indexing based on group # Adjust pch and cex according to your preference

points(banksia_nmds, display = "sites", pch = 21, cex = 2, col = 'black') # Use colvec with indexing based on group # Adjust pch and cex according to your preference

# Add group ellipses or hulls
ordiellipse(banksia_nmds, group = BanksiaDataProp$Species, draw = "polygon", col = colvec, label = TRUE)

ordihull(banksia_nmds, group = BanksiaDataProp$Species, draw = "polygon", col = colvec, label = TRUE)

# Fit arrows for key compounds - gets cluttered. 
env <- BanksiaDataProp
str(env)
env <- env[,c(1,5,8,9,14,27,30)]
str(env)
fit <- envfit(banksia_nmds, env, permutations = 999, strata = NULL, choices = c(1,2), 
              display = "sites", w = weights(banksia_nmds,display), na.rm = TRUE)
fit <- envfit(banksia_nmds, env, permutations = 999, na.rm = TRUE)

plot(fit, col = "black", labels=list(factors = "", vectors = c("2-Me-butanoic acid", "2-Me-1-nitrobutane", "3-Me-1-nitrobutane", "Sulcatone", "Limonene", "β-Ocimene")))
plot(fit, col = "black", labels=list(factors = "", vectors = c("2-Me-BA.", "2-Me-1-NB", "3-Me-1-NB", "Sulcatone", "Limonene", "β-Ocimene")))

#add stress score to the plot
text(0.6, 0.25, paste("Stress: ", round(banksia_nmds$stress, 2)), adj = 0) # 
text(0.55, 0.21, paste("Stress: ", round(banksia_nmds_abs$stress, 2)), adj = 0) # 

##PERMANOVA

permanova_result <- adonis2(BanksiaDataProp[,2:104] ~ Species, permutations = 999, data = BanksiaDataProp)

print(permanova_result)


###Next - repeat for raw abundance data

set.seed(123)
str(BanksiaData)
BanksiaData$Species <- ordered(BanksiaData$Species, levels = species_order)
boxplot(`(E)-β-Ocimene` ~ Species, data = BanksiaData)

banksia.spp_distmat_abs <-  vegdist(BanksiaData[2:104], method = "bray")

banksia.spp_distmat_abs <- as.matrix(banksia.spp_distmat_abs, labels = T)

banksia_nmds_abs <- metaMDS(banksia.spp_distmat_abs,
                        k = 9,
                        maxit = 999, 
                        noshare = TRUE, autotransform = FALSE, # if TRUE performs Wiscouncin double standardisation - it's already transformed so this won't do much anyway
                        trymax = 500,
                        wascores = TRUE) # distance = "jaccard",is an alternative to 'bray'

# Shepards test/goodness of fit
goodness(banksia_nmds_abs) # Produces a results of test statistics for goodness of fit for each point
stressplot(banksia_nmds_abs) # Produces a Shepards diagram

# Plotting points in ordination space
par(mfrow=c(1,1))

plot(banksia_nmds_abs, "sites")   # Produces distance 
orditorp(banksia_nmds_abs, "sites")  

colvec <- viridis(option = "plasma", (9))

sppscores(banksia_nmds_abs) <- banksia.spp_distmat_abs

species_scores 

#simple plot
plot(banksia_nmds_abs, display = "sites")
ordiellipse(banksia_nmds_abs,group=BanksiaData$Species,draw="polygon",col=colvec, label=T)

#plot points with color scheme
plot(banksia_nmds_abs, display = "sites", type = "n") # type = "n" prevents plotting points initially

points(banksia_nmds_abs, display = "sites", pch = 19, cex = 2, col = colvec[BanksiaData$Species]) # Use colvec with indexing based on group # Adjust pch and cex according to your preference

points(banksia_nmds_abs, display = "sites", pch = 21, cex = 2, col = 'black') # Use colvec with indexing based on group # Adjust pch and cex according to your preference

# Add group ellipses or hulls
ordiellipse(banksia_nmds_abs, group = BanksiaData$Species, draw = "polygon", col = colvec, label = TRUE, cex = 1, font = 1)

centroids <- aggregate(scores(banksia_nmds_abs),
                       by = list(BanksiaData$Species),
                       FUN = mean)

# Add labels manually with adjusted positions
text(centroids[, 2], centroids[, 3] + 0.1,  # slight vertical offset
     labels = centroids[, 1],
     cex = 1.2,
     font = 1)


ordihull(banksia_nmds_abs, group = BanksiaData$Species, draw = "polygon", col = colvec, label = TRUE)

# Fit arrows for key compounds - don't use here
env <- BanksiaData
str(env)
env <- env[,c(1,5,8,9,14,27,30)]
str(env)
fit <- envfit(banksia_nmds_abs, env, permutations = 999, strata = NULL, choices = c(1,2), 
              display = "sites", w = weights(banksia_nmds_abs,display), na.rm = TRUE)
fit <- envfit(banksia_nmds_abs, env, permutations = 999, na.rm = TRUE)

plot(fit, col = "black", labels=list(factors = "", vectors = c("2-Me-butanoic acid", "2-Me-1-nitrobutane", "3-Me-1-nitrobutane", "Sulcatone", "Limonene", "β-Ocimene")))
plot(fit, col = "black", labels=list(factors = "", vectors = c("2-Me-BA.", "2-Me-1-NB", "3-Me-1-NB", "Sulcatone", "Limonene", "β-Ocimene")))

#add stress score to the plot
text(0.33, 0.26, paste("Stress: ", round(banksia_nmds_abs$stress, 2)), adj = 0) # 
text(0.55, 0.22, paste("Stress: ", round(banksia_nmds_abs$stress, 2)), adj = 0) # 

text(0.4, -0.45, "PERMANOVA: Df = 8, R2 = 0.68, F = 11.1, P = 0.001")

##PERMANOVA

permanova_result_abs <- adonis2(BanksiaData[,2:104] ~ Species, permutations = 999, data = BanksiaData)
permanova_result_abs


### Try NMDS with presence-absence data: 

BanksiaData_01 <- BanksiaData %>%
  mutate(across(2:104, ~ ifelse(. != 0, 1, 0)))
str(BanksiaData_01)
set.seed(123)

banksia.spp_distmat_01 <-  vegdist(BanksiaData_01[2:104], method = "bray")

banksia.spp_distmat_01 <- as.matrix(banksia.spp_distmat_01, labels = T)

banksia_nmds_01 <- metaMDS(banksia.spp_distmat_01,
                            k = 9,
                            maxit = 999, 
                            noshare = TRUE, autotransform = TRUE, # if TRUE performs Wiscouncin double standardisation - it's already transformed so this won't do much anyway
                            trymax = 500,
                            wascores = TRUE) # distance = "jaccard",is an alternative to 'bray'


# Shepards test/goodness of fit
goodness(banksia_nmds_01) # Produces a results of test statistics for goodness of fit for each point
stressplot(banksia_nmds_01) # Produces a Shepards diagram

# Plotting points in ordination space
par(mfrow=c(1,1))

plot(banksia_nmds_01, "sites")   # Produces distance 
orditorp(banksia_nmds_01, "sites")  

colvec <- viridis(option = "plasma", (9))

sppscores(banksia_nmds_01) <- banksia.spp_distmat_01
species_scores

#simple plot
plot(banksia_nmds_01, display = "sites")
ordiellipse(banksia_nmds_01,group=BanksiaData_01$Species,draw="polygon",col=colvec, label=T)


##Procrustes to compare ordinations generated from raw abundance data (sqrt-transformed) and proportion data w

procrustes_result <- procrustes(banksia_nmds, banksia_nmds_abs)
procrustes_result
summary(procrustes_result)

# Significance test (randomization-based)
protest_result <- protest(banksia_nmds, banksia_nmds_abs, permutations = 999)
protest_result
summary(protest_result)

# Plotting the Procrustes comparison
plot(procrustes_result, kind = 1, main = "Procrustes Comparison")


## Heat map



"red4" 

library(readxl)
library(reshape2)

RI_types_data <- read_xlsx("scent_types(4-7).xlsx")
str(RI_types_data) #has metadata for the compounds 

compound_order <- ordered(RI_types_data$names)
compound_order 
RI_types_data$names <- ordered(RI_types_data$names, levels = compound_order)

RI_types_data$RI <-  as.integer(RI_types_data$RI)
name_RI <- paste(RI_types_data$names, " [", RI_types_data$RI, "]", sep = "")
name_RI

str(BanksiaDataProp) #leaf compounds removed 

colnames(BanksiaDataProp) <- c("Species",name_RI)

head(BanksiaDataProp[,1:12])

agg_banksia_data <- aggregate(x = BanksiaDataProp[,2:ncol(BanksiaDataProp)], 
                              by = list(species = BanksiaDataProp$Species), 
                              FUN = "median", simplify = TRUE)
str(agg_banksia_data)


#Base R - full data
Banksia_mat <- as.matrix(agg_banksia_data[,2:ncol(agg_banksia_data)])
heatmap(Banksia_mat)
# silly, most look blank 

# Subset - top 50 compunds

compound_means <- colMeans(BanksiaDataProp[,2:ncol(BanksiaDataProp)])
compound_means

compound_sums <- colSums(BanksiaDataProp[,2:ncol(BanksiaDataProp)])

top_70_compounds <- names(sort(compound_sums, decreasing = TRUE)[1:70]) #beyond 69 median abundances are zero for all species
top_70_compounds


Banksia_70 <- tibble(Species = ordered(agg_banksia_data[,1]), agg_banksia_data[,top_69_compounds])
Banksia_70
str(Banksia_70)

#one way to do it, but better alternative below:
Banksia_df_heatmap <- tidyr::gather(agg_banksia_data, key = "Compound", value = "Abundance", species)
str(Banksia_df_heatmap)
Banksia_df_heatmap$Compound <- as.factor(Banksia_df_heatmap$Compound)

#Better: keeps the order of columns on the plot
melted_data <- melt(Banksia_70, id.vars = "Species")
str(melted_data)
colnames(melted_data) <- c("Species", "Compound", "Abundance")
melted_data$Species <- ordered(melted_data$Species, levels = species_order)
str(melted_data)

heatmap <- ggplot(melted_data, aes(x = Species, y = Compound, fill = Abundance)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "red3") +
  theme_minimal() +
  theme(axis.title.x = element_blank(),       # Remove x-axis labels
        axis.text.y = element_text(size = 9, color = "black"),  # Adjust y-axis label size
        axis.title.y = element_blank(),       # Remove y-axis title
        axis.text.x = element_text(size = 14, color = "black", vjust = 1.1, hjust = 1.1, angle = 45),  # Adjust x-axis title position
        panel.grid = element_blank(),         # Remove gridlines
        plot.title = element_blank(),         # Remove plot title
        axis.ticks = element_blank())+
  labs(fill = "rel. abundance") 
heatmap
heatmap + scale_fill_viridis_c(option = "magma")


##### repeat for raw (absolute abundance data - sqrt) but with the same top 50 compounds

RI_types_data <- read_xlsx("scent_types(4-7).xlsx")
str(RI_types_data) #has metadata for the compounds 

RI_types_data$RI <-  as.integer(RI_types_data$RI)
name_RI <- paste(RI_types_data$names, " [", RI_types_data$RI, "]", sep = "")
name_RI

colnames(BanksiaData) <- c("Species",name_RI)

agg_banksia_data_abs <- aggregate(x = BanksiaData[,2:ncol(BanksiaData)], 
                                  by = list(species = BanksiaData$Species), 
                                  FUN = "median", simplify = TRUE)
str(agg_banksia_data_abs)


#Base R - full data
Banksia_mat_abs <- as.matrix(agg_banksia_data_abs[,2:ncol(agg_banksia_data_abs)])
heatmap(Banksia_mat_abs)
# silly, most look blank 

# Subset - top 50 compunds

compound_means <- colMeans(BanksiaData[,2:ncol(BanksiaData)])
compound_means
length(compound_means)
compound_sums <- colSums(agg_banksia_data_abs[,2:ncol(BanksiaData)])


top_70_compounds_abs <- names(sort(compound_sums, decreasing = TRUE)[1:70]) # initially I did top 50 to keep the figure small. but can add a few more to show patterns more fully. 75 is all  you need, though - the medians are zero for the reminder
top_70_compounds_abs


Banksia_70_abs <- tibble(Species = ordered(agg_banksia_data_abs[,1]), agg_banksia_data_abs[,top_70_compounds_abs])
Banksia_70_abs
str(Banksia_70_abs)

#Better: keeps the order of columns on the plot
melted_data_abs <- melt(Banksia_70_abs, id.vars = "Species")
str(melted_data_abs)
colnames(melted_data_abs) <- c("Species", "Compound", "Abundance")
melted_data_abs$Species <- ordered(melted_data_abs$Species, levels = species_order)
str(melted_data_abs)

heatmap <- ggplot(melted_data_abs, aes(x = Species, y = Compound, fill = Abundance)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "red3") +
  theme_minimal() +
  theme(axis.title.x = element_blank(),       # Remove x-axis labels
        axis.text.y = element_text(size = 9, color = "black"),  # Adjust y-axis label size
        axis.title.y = element_blank(),       # Remove y-axis title
        axis.text.x = element_text(size = 14, color = "black", vjust = 1.1, hjust = 1.1, angle = 45),  # Adjust x-axis title position
        panel.grid = element_blank(),         # Remove gridlines
        plot.title = element_blank(),         # Remove plot title
        axis.ticks = element_blank())+
  labs(fill = "abundance") 
heatmap
heatmap + scale_fill_viridis_c(option = "magma")


#horizontal (with labels on the right)

heatmap <- ggplot(melted_data_abs, aes(x = Species, y = Compound, fill = Abundance)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "red3") +
  theme_minimal() +
  theme(legend.position = "right",
        axis.title.x = element_blank(),       # Remove x-axis labels
        axis.text.y = element_text(size = 10, color = "black",  vjust = 1.0, hjust = 1.0, angle = 180),  # Adjust y-axis label size
        axis.title.y = element_blank(),       # Remove y-axis title
        axis.text.x = element_text(size = 14, color = "black", face = 'italic',  vjust = 0.080, hjust = 1.0, angle = 90),  # Adjust x-axis title position
        panel.grid = element_blank(),         # Remove gridlines
        plot.title = element_blank(),         # Remove plot title
        axis.ticks = element_blank())+
  scale_y_discrete(position = "left") + #puts the axis labels upside down on the left - can;t think of a better way - need to cut and past to the other side of the chart
  
  labs(fill = "Abundance") 
heatmap



###SCENT RICHNESS


BanksiaDiv_spp <- read.csv('BanksiaDiv_spp.csv')

par(mfrow = c(1,1))
boxplot(Richness ~ Species, data = BanksiaDiv_spp)
write.csv(BanksiaDiv_spp, file = "Banksia_scent_div.csv", row.names = FALSE) #export the results to csv


hist(BanksiaDiv_spp$Richness) 

model1 <- glmmTMB(Richness ~ Species,
                  family = nbinom2(link = "log"),
                  data = BanksiaDiv_spp) 
summary(model1)

model2 <- glmmTMB(Richness ~ Species,
                  family = nbinom1(link = "log"),
                  data = BanksiaDiv_spp) 
summary(model2)

model3 <- glmmTMB(Richness ~ Species,
                  family = gaussian(),
                  data = BanksiaDiv_spp) 
summary(model3)

res <- anova(model1, model2)
res

emm <- emmeans(model1, ~ Species, type = "response")
pairs(emm, adjust = "Tukey")
pairs(emm, adjust = "none")



###scent diversity



BanksiaDiv_spp <- tibble(Species = BanksiaDataProp$Species, #or $Group
                         FuncHillDiv = BanksiaDiv$FuncHillDiv, 
                         Richness = BanksiaDiv_q0$HillDiv)
BanksiaDiv_spp

BanksiaDiv_spp <- read.csv("Banksia_scent_div.csv")


species_order <- c("B. kippistiana", "B. sessilis", "B. splendida", "B. menziesii", "B. nobilis", "B. sphaerocarpa",
                   "B. catoglypta", "B. shuttleworthiana", "B. subulata")

pollinator_data$Species <- ordered(pollinator_data$Species, levels = species_order)
str(pollinator_data)
head(pollinator_data)

pollinator_data_long <- pivot_longer(pollinator_data, 
                                     cols=c(9:13,20), ##change these values 
                                     names_to = "Pollinator", 
                                     values_to = "Visits",
                                     values_drop_na = TRUE)

str(pollinator_data_long)
pollinators_order <- c("Honey possum", "dunnarts", "mice", "White-cheeked HE", "Tawny-crowned HE",
                       "Brown HE", "other birds", "moths") 

pollinator_data_long$Pollinator <- ordered(pollinator_data_long$Pollinator, levels = pollinators_order)#

pollinator_data_freq <- pollinator_data_long %>% 
  mutate(visitation_freq = Visits/Survey_length)

str(pollinator_data_freq)

summary1 <- pollinator_data_freq %>%
  group_by(Pollinator, Species) %>%
  summarise(mean = mean(visitation_freq), 
            se = sd(visitation_freq) / sqrt(n()))
summary1

sample_sizes <- pollinator_data %>%
  group_by(Species) %>%
  summarise(sample_size = n())
sample_sizes  



## Bar chart to visualise visitation data

## Create the plot to visualise trends in the data - groups by pollinator type
plot1 <- ggplot(summary1, aes(x = Species, y = mean, fill = Pollinator)) +
  geom_bar(stat = "identity", position = "dodge", colour = "black", width = 0.9) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), 
                position = position_dodge(width = 0.9),width = 0.5) +
  labs(x = "", y = "Mean visits per hour (+/- SE)", title = "") +
  theme_classic() +
  theme(legend.position = 'top', legend.box = 'horizontal',
        legend.text = element_text(size = 14),  # Adjust the text size of the legend
        legend.title = element_text(size = 16)) 
plot1 + theme(legend.position = c(0.87, 0.72))+
  scale_fill_viridis(discrete = "TRUE")+
  labs(fill = "Potential pollinator group") # This line changes the legend title

colour_scale <- c("#FDE725FF","#DCE319FF","#B8DE29FF", "#39568CFF","#453781FF","#440154FF")

colour_scale <- c("#42049EFF", "#99159FFF", "#BC3488FF", "#EC7754FF", "#FDC927FF", "#F0F921FF")

colour_scale <-  c("#F0F921FF","#FCD225FF" ,"#ED7953FF","#8707A6FF","#3E049CFF","#0D0887FF")

colour_scale <- c("#F0F921FF","#FCD225FF","#F58C46FF" ,"#BC3488FF", "#6300A7FF","#0D0887FF")

colour_scale <- rev(viridis_pal(option = "C")(12))
print(colour_scale)

plot1 + theme(legend.position = c(0.82, 0.79))+
  theme(
    axis.text.x = element_text(size = 16, color = "black", angle = 45, vjust = 1.0, hjust = 1.0), 
    axis.text.y = element_text(size = 16, color = "black"),
    axis.title = element_text(size = 16),
    plot.title = element_text(size = 16)
  )+
  scale_fill_manual(values = colour_scale)+
  labs(fill = "potential pollinator")+ # This line changes the legend title
  coord_cartesian(ylim = c(0.0150, 0.4))


## Horizontal bar plot with reversed order

# Alternatively - good for horizontal plot, 
# change order of factorsand invert color scale
rev_species_order <- rev(species_order)
summary1$Species <- ordered(summary1$Species, levels = rev_species_order)#

rev_pollinators_order <- rev(pollinators_order)
summary1$Pollinator <- ordered(summary1$Pollinator, levels = rev_pollinators_order)#

rev_colour_scale <- rev( c("#FDE725FF", "#DCE319FF", "#B8DE29FF", "#33638DFF", "#404788FF", "#481567FF"))

plot2 <- ggplot(summary1, aes(x = Species, y = mean, fill = Pollinator)) +
  geom_bar(stat = "identity", position = "dodge", colour = "black", width = 0.95) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), 
                position = position_dodge(width = 0.95),width = 0.5) +
  labs(x = "", y = "Mean visits per hour (+/- SE)", title = "") +
  theme_classic() +
  theme(
    legend.position = c(0.8, 0.85), 
    legend.text = element_text(size = 14),  # Adjust the text size of the legend
    legend.title = element_text(size = 16)
  )+
  theme(
    axis.text.x = element_text(size = 16, color = "black"),
    axis.text.y = element_text(size = 16, color = "black"),
    axis.title = element_text(size = 16),
    plot.title = element_text(size = 16)
  )+
  scale_fill_manual(values = rev_colour_scale) +
  labs(fill = "Potential pollinator group")+
  coord_flip()+
  guides(fill = guide_legend(reverse = TRUE))+
  labs(fill = "Potential pollinator")  # This line changes the legend title

plot2




# Negative binomial regression: visitation ~ scent richness 

str(pollinator_data)
# Sum all visits by mammals
pollinator_data <- pollinator_data %>% 
  mutate(MAMMALS = `Honey possum` + `dunnarts` + `mice`) %>% 
  mutate(BIRDS = `White-cheeked HE` + `Tawny-crowned HE` + `other birds`)



# Negative binomial regression: visitation ~ scent richness and nitros

str(pollinator_data)
# Sum all visits by mammals
pollinator_data <- pollinator_data %>% 
  mutate(MAMMALS = `Honey possum` + `dunnarts` + `mice`) %>% 
  mutate(BIRDS = `White-cheeked HE` + `Tawny-crowned HE` + `other birds`)


# load and aggregate the scent and richness data: 

BanksiaDiv_spp <- read.csv("Banksia_scent_div.csv", row.names = NULL) #from chemodiv head(BanksiaDiv_spp)
boxplot(BanksiaDiv_spp$Richness~BanksiaDiv_spp$Species)
BanksiaDiv_spp

agg_Banksia_scent <- aggregate(BanksiaDiv_spp[,3:4], 
                               by = list(BanksiaDiv_spp$Species), 
                               FUN = "median")          
str(agg_Banksia_scent)

colnames(agg_Banksia_scent) <- c("Species", "FuncHillDiv", "Richness")



agg_nitros <- aggregate(BanksiaData[, c(8,9,14)],
                       by = list(BanksiaData$Species),
                       FUN = "median") #nitros and sulcatone

str(agg_nitros)


agg_Banksia_scent$Species <- ordered(agg_Banksia_scent$Species, levels = species_order)
agg_Banksia_scent

# Merge the datasets by species
merged_data1 <- merge(pollinator_data, agg_Banksia_scent, by = "Species")
str(merged_data1)

merged_data_abs <- merge(pollinator_data, BanksiaData, by = "Species")
str(merged_data_abs)

# Fit a GLMM - Richness

model_scent <- glmmTMB(MAMMALS ~ Richness + offset(log(Survey_length)) + (1 | Species), 
                       family = nbinom2(link = "log"), 
                       data = merged_data1)
model_scent
summary(model_scent)


model_scent_birds <- glmmTMB(BIRDS ~ Richness + offset(log(Survey_length)) + (1 | Species), 
                       family = nbinom2(link = "log"), 
                       data = merged_data)
model_scent_birds
summary(model_scent_birds)

#Check if including zero-inflation improves model:

model_scent_zi <- glmmTMB(MAMMALS ~ Richness + offset(log(Survey_length)) + (1 | Species), 
                          family = nbinom2(link = "log"), 
                          ziformula = ~ Richness + (1|Species),
                          data = merged_data1)
model_scent_zi
summary(model_scent_zi)

# Compare models with/without zi
res <- anova(model_scent, model_scent_zi)
res




# cant get the predict() function to work with offset term in the model. 
# Plots to visualise the relationship (using log-transformed visitation freq)

merged_data_log_freq <- merged_data1 %>% 
  mutate(MAMMALS_LOG_FREQ = log((MAMMALS/Survey_length)+1))
str(merged_data_log_freq)

# Richness: Create a scatter plot - log-transforming the freq. of visitation so that a linear regression can be applied directly to the data
plot5 <- ggplot(data = merged_data_log_freq, aes(x = Richness, y = MAMMALS_LOG_FREQ, color = Species)) +
  geom_point(alpha = 0.6, color = "black", fill = "grey", size =4, shape = 20) + # Add points
  geom_jitter(height = 0.02, width = 0.1, alpha = 0.7, size = 6) + 
  geom_smooth(method = "lm", se = TRUE, color = "black") + # Add linear regression line
  labs(x = "Median compound richness", y = "log(mammal visits per hour)") + # Add axis label: Log mammal visits per hour
  ggtitle("") + # or add title: Floral Visitation by Non-flying Mammals vs Compound Richness
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 18, color = "black"),
    axis.text.y = element_text(size = 18, color = "black"),
    axis.title = element_text(size = 20),
    plot.title = element_text(size = 16),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 18)
  )
plot5 + scale_color_viridis_d(option = "plasma") + # Change color scale to plasma option of viridis
coord_cartesian(xlim = c(0.075, max(merged_data_log_freq$Richness)+1), ylim = c(0.00, max(merged_data_log_freq$MAMMALS_LOG_FREQ)))+
theme(legend.position = c(0.2,0.80))


# Richness - no jitter: Create a scatter plot - log-transforming the freq. of visitation so that a linear regression can be applied directly to the data
plot5 <- ggplot(data = merged_data_log_freq, aes(x = Richness, y = MAMMALS_LOG_FREQ, color = Species)) +
  geom_point(alpha = 0.6, color = "black", size =7, shape = 21) + # Add points
  geom_jitter(height = 0.00, width = 0.00, alpha = 0.6, size = 7) + 
  geom_smooth(method = "lm", se = TRUE, color = "black") + # Add linear regression line
  labs(x = "Median number of compounds in floral blend", y = "log(mammal visits per hour)") + # Add axis label: Log mammal visits per hour
  ggtitle("") + # or add title: Floral Visitation by Non-flying Mammals vs Compound Richness
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 18, color = "black"),
    axis.text.y = element_text(size = 18, color = "black"),
    axis.title = element_text(size = 20),
    plot.title = element_text(size = 16),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 18)
  )
plot5 + scale_color_viridis_d(option = "plasma") + # Change color scale to plasma option of viridis
  coord_cartesian(xlim = c(0.075, max(merged_data_log_freq$Richness)+1), ylim = c(0.00, max(merged_data_log_freq$MAMMALS_LOG_FREQ)))+
  theme(legend.position = c(0.2,0.80))

## scatter plots for nitroalkanes

# merge nitros and pollinator data and calculate log freq. of visitation by mice and HPs

str(pollinator_data)
str(agg_nitros)
colnames(agg_nitros) <- c("Species", "2MeN", "3MeN","Sulcatone")

merged_data3 <- merge(pollinator_data, agg_nitros, by = "Species")
str(merged_data3)

merged_data3 <- merged_data3 %>% 
  mutate(log_mice = log((mice/Survey_length)+1)) %>% 
  mutate(log_hp = log((`Honey possum`/Survey_length)+1))

str(merged_data3)
library(tidyverse)
merged_data4 <- merged_data3 %>% 
  filter(Species != "B. subulata")
str(merged_data4)
merged_data4 <- merged_data4 %>% 
  filter(Species != "B. sphaerocarpa")

# Fit a GLMM - nitros

library(glmmTMB)

hist(merged_data3$`3MeN`)
hist(merged_data3$`2MeN`)
hist(merged_data3$`Sulcatone`)


model_nitros_mice <- glmmTMB(mice ~ `2MeN` + `3MeN` + Sulcatone + offset(log(Survey_length)) + (1 | Species), 
                             family = nbinom2(link = "log"), 
                             data = merged_data3)
model_nitros_mice

summary(model_nitros_mice)

model_nitros_mice1 <- glmmTMB(mice ~ `2MeN` + `3MeN` + Sulcatone + offset(log(Survey_length)) + (1 | Species), 
                                                       family = nbinom2(link = "log"), 
                                                       data = merged_data4) # without B. subulata
model_nitros_mice1
summary(model_nitros_mice1)


model_nitros_hp<- glmmTMB(`Honey possum` ~ `2MeN` + `3MeN` + Sulcatone + offset(log(Survey_length)) + (1 | Species),  
                                family = nbinom2(link = "log"), 
                                   data = merged_data3)
summary(model_nitros_hp)

model_nitros_wch <- glmmTMB(`BIRDS` ~ `2MeN` + `3MeN` + Sulcatone + offset(log(Survey_length)) + (1 | Species),  
                          family = nbinom2(link = "log"), 
                          data = merged_data3)
summary(model_nitros_wch)

str(pollinator_data_freq)
hp <- sum(merged_data3$`Honey Possum`)
boxplot(pollinator_data_freq$visitation_freq~pollinator_data_freq$Pollinator)
boxplot(pollinator_data_freq$visitation_freq~pollinator_data_freq$Pollinator)
mean_values <- tapply(pollinator_data_freq$visitation_freq, pollinator_data_freq$Pollinator, mean)

# Create the boxplot
boxplot(pollinator_data_freq$visitation_freq ~ pollinator_data_freq$Pollinator)

# Add mean points to the boxplot
points(mean_values, col = "red", pch = 19)

# Mice ~ nitros scatter plot - log-transforming the freq. of visitation so that a linear regression can be applied directly to the data
plot4 <- ggplot(data = merged_data3, aes(x = `2MeN`, y = log_mice, color = Species)) +
  geom_point(alpha = 0.2, color = "black", fill = "grey") + # Add points
  geom_jitter(width = 0.002, height = 0.01, alpha = 0.5, size = 2.5) + 
  geom_smooth(method = "lm", se = TRUE, color = "black") + # Add linear regression line
  labs(x = "Rel. abundanance 2-Me-1-nitrobutane", y = "Log (mice visits per hour)") + # Add axis labels
  ggtitle("") + # or add title: Floral Visitation by Non-flying Mammals vs Scent Complexity
  theme_classic()+
  theme(
    axis.text.x = element_text(size = 18, color = "black"),
    axis.text.y = element_text(size = 18, color = "black"),
    axis.title = element_text(size = 20),
    plot.title = element_text(size = 16),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 18)
  )
plot4
plot4 + annotate("text", x = 0.05, y = 0.12, label = "log(y) = 11.1x  +/-8.5 SE (p = 0.19)", size = 7)+
  theme(legend.position = "none")+
  coord_cartesian(xlim = c(0.001, 0.08), ylim = c(0.005, max(merged_data3$log_mice)))








# Richness: Create a scatter plot - log-transforming the freq. of visitation so that a linear regression can be applied directly to the data
plot5 <- ggplot(data = merged_data_freq, aes(x = Richness, y = MAMMALS_FREQ, color = Species)) +
  geom_point(alpha = 0.2, color = "black", fill = "grey") + # Add points
  geom_jitter(width = 0.5, height = 0.01, alpha = 0.4, size = 2) + 
  labs(x = "Compund richness", y = "Visits per hour") + # Add axis labels
  ggtitle("Floral Visitation by Non-flying Mammals vs Compound Richness") + # Add title
  theme_minimal()+
  theme(
    axis.text.x = element_text(size = 14, color = "black"),
    axis.text.y = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16),
    plot.title = element_text(size = 14)
  )
plot5



install.packages("rlang")
library(rlang)

install.packages("classyFireR")
remotes::install_github('aberHRML/classyfireR')
library(classyfireR)

str(BanksiaDataProp)
str(BanksiaComps)

try <-  get_classification("JARKCYVAAOWBJS-UHFFFAOYSA-N")
try

InChI_Keys <- BanksiaComps$inchikey
InChI_Keys

Classification_List <- purrr::map(InChI_Keys, get_classification)

Classification_List[41:81]




