library(phyloseq)
library(BiocGenerics)
library(S4Vectors)
library(stats4)
library(IRanges)
library(XVector)
library(GenomeInfoDb)
library(Biostrings)
library(tidyverse)

setwd("~/Desktop/R/bacteria/equisetum/")

# Read in OTU table, taxonomy table and fasta file to create initial phyloseq object

# Read in OTU table
otudata_bacteria <- read.delim("otutable_UPARSE_222bp(1).txt", row.names = 1)
otudata_bacteria[is.na(otudata_bacteria)] = 0
row.names(otudata_bacteria)
colnames(otudata_bacteria)
OTU_bacteria = otu_table(otudata_bacteria, taxa_are_rows = TRUE)
OTU_bacteria

# Read in taxonomy table and format to match CONSTAX taxonomy table
taxdata_bacteria <- read.delim("otus_222bp_rdp(1).sintax", header = FALSE, row.names = 1)
taxdata_bacteria
row.names(taxdata_bacteria)
colnames(taxdata_bacteria)
TAX_bacteria1 <- as.matrix(taxdata_bacteria)
TAX_bacteria2 <- TAX_bacteria1[,3]
TAX_bacteria3 <- as.data.frame(TAX_bacteria2)
TAX_bacteria4 <- separate(TAX_bacteria3, TAX_bacteria2, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus"), sep = ",")
TAX_bacteria5 <- separate(TAX_bacteria4, Kingdom, into = c("discard", "Kingdom"), sep = ":")
TAX_bacteria5 <- separate(TAX_bacteria5, Phylum, into = c("discard", "Phylum"), sep = ":")
TAX_bacteria5 <- separate(TAX_bacteria5, Class, into = c("discard", "Class"), sep = ":")
TAX_bacteria5 <- separate(TAX_bacteria5, Order, into = c("discard", "Order"), sep = ":")
TAX_bacteria5 <- separate(TAX_bacteria5, Family, into = c("discard", "Family"), sep = ":")
TAX_bacteria5 <- separate(TAX_bacteria5, Genus, into = c("discard", "Genus"), sep = ":")
TAX_bacteria5 <- TAX_bacteria5[-6]
TAX_bacteria6 <- as.matrix(TAX_bacteria5)
TAX_bacteria = tax_table(TAX_bacteria6)

# find OTUs with taxonomy in wrong column
#grep("^c:", TAX_bacteria$Phylum)
#grep("^o:", TAX_bacteria$Class)
#grep("^g:", TAX_bacteria$Family)

# test case for moving taxonomy to correct column; is there a way to run as phyloseq object?
#grep("^g:", TAX_bacteria[,5])
#TAX_bacteria[4,6] <- TAX_bacteria[4,5]
#TAX_bacteria[4,]

# Read in fasta file
fastadata_bacteria <- readDNAStringSet("otus_222bp(1).fasta", format = "fasta", seek.first.rec = TRUE, use.names = TRUE)
fastadata_bacteria

# Create initial phyloseq object
physeq_bacteria = phyloseq(OTU_bacteria, TAX_bacteria, fastadata_bacteria)
physeq_bacteria

# Remove OTUs with no taxonomy data
physeq_bacteria1 <- subset_taxa(physeq_bacteria, Kingdom == "Bacteria")

# Read in metadata file
sampledata_bacteria <- read.delim("metadata1.txt", header = TRUE, row.names = sample_names(physeq_bacteria))
META_bacteria = sample_data(sampledata_bacteria)
META_bacteria

# Add metadata to phyloseq object
physeq_equi_bac_1 = merge_phyloseq(physeq_bacteria1, META_bacteria)
physeq_equi_bac_1

# Save phyloseq object
save(physeq_equi_bac_1, file="physeq_equi_bac_1.RData")
