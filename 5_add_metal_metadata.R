# this script adds Raphael's metal concentration data to the rare_physeq 
# phyloseq object's metadata file, reformats data for further analyses 
# and renames the object rare_physeq_metal

# load ps object
library(phyloseq)
setwd("~/Desktop/")
load("eq_f_rare_physeq.RData")
rare_physeq

# reorder metadata by original EQ number to match metal data
# convert ps metadata to df
meta_df <- sample_data(rare_physeq)
# get sample IDs as vector
sample <- meta_df$SampleID # "SampleID" for fungi, "Sample.ID" for bacteria
# use for loop to get sample number and pad 1-digit numbers with leading zero
sam_num <- c()
for (x in 1:length(sample)){
  sub <- str_sub(sample[x], start = 3, end = -1L)
  if (str_length(sub) == 1){
    str2 <- paste0("0", sub)
  }
  else {
    str2 <- sub
  }
  sam_num <- append(sam_num, str2)
}
# add padded sample numbers as column to df
meta_df <- cbind(meta_df, sam_num)
# reorder df by sample numbers
meta_df <- meta_df[order(meta_df$sam_num),]

# prepare metal data and add to metadata
# read in metal data
metal <- read.csv("~/Desktop/Roots.csv", header = TRUE)
# create list of one dataframe per metal
metal_list <- split(metal, metal$metal)
# splilt Sb by analyte
Sb_list <- split(metal_list[[19]], metal_list[[19]][5])
# remove Sb from list
metal_list <- metal_list[-19]
# add Sb_list to metal_list
metal_list <- c(metal_list, Sb_list)
# remove K due to incomplete data
metal_list <- metal_list[-11]
# add concentration column to df for all metals in list
for (w in 1:length(metal_list)){
  name <- metal_list[[w]][9,9]
  conc <- as.vector(metal_list[[w]][6])
  names(conc) <- name
  meta_df <- cbind(meta_df, conc)
}
# rename Sb columns
colnames(meta_df)[29] <- "Sb 206.836" # 29 for fungi, 27 for bacteria
colnames(meta_df)[30] <- "Sb 217.582" # 30 for fungi, 28 for bacteria

# adjust metadata for downstream analysis
# reorder metadata so that it matches rest of ps object
meta_df <- meta_df[order(meta_df$Renamed),] # $Renamed for fungi, $X for bacteria
# correct data types
meta_df <- type.convert(meta_df, as.is =TRUE)
# create Copper levels column for LEfSe
CU <- meta_df$Cu
plot(CU)
Cu <- CU >= mean(CU)+sd(CU) # no datapoints are lower than one sd from the mean
Cuf <- factor(Cu)
levs <- c('Low_Cu','High_Cu')
Cu_levels<- levs[Cuf]
meta_df <- data.frame(meta_df, Cu_levels)

# recreate ps object
rare_physeq_sample_data <- sample_data(meta_df)
rare_physeq_metal <- merge_phyloseq(otu_table(rare_physeq), tax_table(rare_physeq), refseq(rare_physeq), rare_physeq_sample_data)

# Save phyloseq object
save(rare_physeq_metal, file="f_rare_physeq_metal.RData")
