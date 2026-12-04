library(VennDiagram)
library(phyloseq)
library(tidyverse)

load("~/Desktop/f_rare_physeq_metal.RData")

# convert otu table to data frame
otu_df <- as.data.frame(otu_table(rare_physeq_metal))

# convert metadata to data frame
meta_df <- as.data.frame(sample_data(rare_physeq_metal))

# get list of samples by host
origin_list <- split(meta_df, meta_df$Origin)

# get data frame of grass samples and IDs
grass <- origin_list$'Grass root'[,2]
# get vector of grass samples
grass_samples <- row.names(grass)
# remove OTUs without any grass reads
grass_ps <- prune_samples(grass_samples, rare_physeq_metal)
grass_ps_nz <- subset_taxa(grass_ps, rowSums(otu_table(grass_ps)) > 0)
# get list of grass OTUs
grass_otus <- row.names(otu_table(grass_ps_nz))

# repeat for equisetum
equisetum <- origin_list$`Equisetum root`[,2]
eq_samples <- row.names(equisetum)
eq_ps <- prune_samples(eq_samples, rare_physeq_metal)
eq_ps_nz <- subset_taxa(eq_ps, rowSums(otu_table(eq_ps)) > 0)
eq_otus <- row.names(otu_table(eq_ps_nz))

# set where to save figures
setwd("~/Desktop/Equisetum_plots/")

# create venn diagram by host
venn.diagram(
  x = list(grass_otus, eq_otus),
  category.names = c("Grass OTUs" , "Equisetum OTUs"),
 # filename = NULL,
  filename = 'b_venn_diagramm.png',
  output=TRUE,

  # labels
  # Set names
  main = "a) Fungi",
  main.fontface = "bold",
  cat.cex = 1,
  cat.fontface = "bold",
  cat.default.pos = "text",
  #cat.pos = c(300, 300),
 # cat.dist = c(0.035, 0.035),
  #cat.fontfamily = "sans",
  
  # colors
  col=c("#3D310Aff", '#21908dff'),
  fill = c(alpha("#3D310Aff",0.3), alpha('#21908dff',0.3)),
)