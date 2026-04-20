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


# create bacteria/fungi column 
alphaDiv_df$Library <- "Fungi"

# rename first dataframe to avoid writing over with second
combined_alpha_df <- alphaDiv_df

# use code above to generate other dataframe, add bacteria/fungi column

# combine bacteria and fungi dataframes
combined_alpha_df <- rbind(combined_alpha_df,alphaDiv_df)

# save dataframe
write.csv(combined_alpha_df,"~/Desktop/R/alpha.txt")

# create boxplot
ggplot(data = combined_alpha_df,
       mapping = aes(x = Library, y = Shannon)
) +
  geom_boxplot()
ggsave("alpha.png")
