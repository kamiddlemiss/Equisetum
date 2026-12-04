# this script checks statistical significance using PERMANOVA

library(phyloseq)
setwd("~/Desktop/")
load("b_rare_physeq_metal.RData")
rare_physeq_metal

# transpose OTU abundance table
rare_otu_metal_t <- t(otu_table(rare_physeq_metal))
# get metal meta data
rare_meta <- sample_data(rare_physeq_metal)
rare_meta_metal <- rare_meta[,5:28] # [,7:30] for fungi,[,5:28] for bacteria


# PERMANOVA
library(vegan)

# check if community abundances differ by host species
set.seed(21)
adonis2(
  rare_otu_metal_t ~ rare_meta$Origin,
  method = "bray"
)

# check if community abundances differ by metal concentration
set.seed(7)
adonis2(
  rare_otu_metal_t ~ rare_meta$Al,
  method = "bray"
)

## list of metals to check
# "Al"         "As"         "Ba"         "Be"         "Ca"         "Cd"        
# "Co"         "Cr"         "Cu"         "Fe"         "K "         "Li"         "Mg"         "Mn"         "Mo"         "Na"        
# "Ni"         "Pb"         "Se"         "Sr"         "U "         "V "         "Zn"         "Sb 206.836" "Sb 217.582"

## or run as a loop:
for (i in 1:length(colnames(rare_meta_metal))){
  t <- rare_meta_metal[,i]
   set.seed(7)
resu  <- adonis2(
    rare_otu_metal_t ~ t[[1]],
    method = "bray"
  )
print(colnames(rare_meta_metal)[i])
print(resu)
}
