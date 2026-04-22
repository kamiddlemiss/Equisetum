# alpha diversity
library(phyloseq)
library(vegan)
library(ggplot2)

# set working directory
setwd("~/Desktop/R/fungi/equisetum/")

# load rarefied data for alpha diversity
load("rare_physeq.RData")

# convert otutable to dataframe
rare_df <- as.data.frame(otu_table(rare_physeq))

# make vector of sample names
Sample <- c(colnames(rare_df))

# calculate Shannon values and add to vector
Shannon = c()
for (n in 1:nrow(alphaDiv_df)) {
  alphaDiv<- diversity(rare_df[,n], "shannon")
  Shannon <- append(Shannon, alphaDiv)
}

# create vector of sample type data
rare_meta_df <- as.data.frame(sample_data(rare_physeq))
Origin <- rare_meta_df$Origin
SampleID <- rare_meta_df$Sample.ID

# create dataframe of sample names, alpha diversity and root type
alphaDiv_df <- data.frame(Sample, Shannon, Origin, SampleID)

# show dataframe
alphaDiv_df

# create boxplot
ggplot(data = alphaDiv_df,
       mapping = aes(x = Origin, y = Shannon)
) +
  geom_boxplot()
ggsave("alpha.png")


################################################################################
# create boxplot with fungi and bacteria

# create bacteria/fungi column 
alphaDiv_df$Library <- "Bacteria"

# rename first dataframe to avoid writing over with second
fungi <- alphaDiv_df
fungi

# use code above to generate other dataframe, add bacteria/fungi column

# combine bacteria and fungi dataframes
combined_alpha_df <- rbind(fungi,alphaDiv_df)

# save dataframe
write.csv(combined_alpha_df,"~/Desktop/R/alpha.txt")

# create boxplot
ggplot(data = combined_alpha_df,
       mapping = aes(x = Library, y = Shannon)
) +
  geom_boxplot()
ggsave("alpha.png")

################################################################################
# test for significance

# hard code in transect number
Transect <- c(2,2,2,3,3,3,3,3,3,1,1,1,1,1,1,2,2,2)
# convert transect numbers to categories
Transect <- as.character(Transect)

# add transect vector to dataframes
fungi <- cbind(fungi, Transect)
fungi

bacteria <- cbind(alphaDiv_df, Transect)
bacteria

# separate by origin
fungi_eq <- subset(fungi, Origin=="Equisetum root")
fungi_gr <- subset(fungi, Origin=="Grass root")
bacteria_eq <- subset(bacteria, Origin=="Equisetum root")
bacteria_gr <- subset(bacteria, Origin=="Grass root")

# perform Kruskal-Wallis tests for significance
kruskal.test(combined$Shannon, combined$Library)

# visualize with boxplots
ggplot(data = bacteria_eq,
       mapping = aes(x = Transect, y = Shannon)
) +
  geom_boxplot()
