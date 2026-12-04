# adapted from https://www.statology.org/random-forest-in-r/
# another good resource https://towardsdatascience.com/random-forest-explained-a-visual-guide-with-code-examples-9f736a6e1b3c/

library(phyloseq)
setwd("~/Desktop/")
load("b_rare_physeq_metal.RData")
rare_physeq_metal

## get data and check
# taxonomy
justtax <- tax_table(rare_physeq_metal)
dim(justtax)
colnames(justtax)
# otu abundances
justotu <- t(otu_table(rare_physeq_metal))
dim(justotu)
# metal concentrations
justmet <- sample_data(rare_physeq_metal)[,5:28] # 7:30 for fungi, 5:28 for bacteria
colnames(justmet)
# copper concentrations
Cu <- sample_data(rare_physeq_metal)[,13] # 15 for fungi, 13 for bacteria
Cu
# copper levels
Cuf <- sample_data(rare_physeq_metal)[,29] # 31 for fungi, 29 for bacteria
Cuf <- Cuf[[1]]
Cuf <- as.factor(Cuf)
Cuf
# host plant
origin <- sample_data(rare_physeq_metal)[,3] # 4 for fungi, 3 for bacteria
origin

# create custom dataset
customdata <- data.frame(Cuf, justotu) # remove copper concentrations with justmet[,-9]

#fit the random forest model
library(randomForest)
model <- randomForest(
  formula = Cuf ~ .,
  data = customdata
)

# display fitted model
model

# produce variable importance plot
varImpPlot(model) 

## find taxonomy of OTUs
justtax[rownames(justtax) == "OTU_101"]
