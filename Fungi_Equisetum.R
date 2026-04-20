# Load required packages
library(phyloseq)
library(BiocGenerics)
library(S4Vectors)
library(stats4)
library(IRanges)
library(XVector)
library(GenomeInfoDb)
library(Biostrings)

# Set working directory
setwd("~/Desktop/R/fungi/")

# Read in OTU table, taxonomy table and fasta file to create initial phyloseq object:

# Read in OTU table
otudata_fungi <- read.delim("otutable_UPARSE_260bp.txt", row.names = 1)
otudata_fungi[is.na(otudata_fungi)] = 0
row.names(otudata_fungi)
colnames(otudata_fungi)
OTU_fungi = otu_table(otudata_fungi, taxa_are_rows = TRUE)
OTU_fungi

# Read in taxonomy table
taxdata_fungi <- read.delim("constax_taxonomy.txt", header = TRUE, row.names = 1)
taxdata_fungi
row.names(taxdata_fungi)
colnames(taxdata_fungi)
TAX_fungi = tax_table(as.matrix(taxdata_fungi))

# Read in fasta file
fastadata_fungi <- readDNAStringSet("otus_260bp.fasta", format = "fasta", seek.first.rec = TRUE, use.names = TRUE)
fastadata_fungi

# Create initial phyloseq object
physeq_fungi = phyloseq(OTU_fungi, TAX_fungi, fastadata_fungi)
physeq_fungi

# Read in metadata file
sampledata_fungi <- read.delim("metadata.txt", header = TRUE, row.names = sample_names(physeq_fungi))
META_fungi = sample_data(sampledata_fungi)
META_fungi

# Add metadata file to phyloseq object
physeq_fungi_1 = merge_phyloseq(physeq_fungi, META_fungi)
physeq_fungi_1

# Clean up taxonomy table formatting (for "constax_taxonomy.txt" taxonomy tables only):

# Remove "_1" from column names
tax_table(physeq_fungi_1)
tax_table(physeq_fungi_1)[, "Kingdom"] <- gsub("_1", "", tax_table(physeq_fungi_1)[, "Kingdom"])
tax_table(physeq_fungi_1)[, "Phylum"] <- gsub("_1", "", tax_table(physeq_fungi_1)[, "Phylum"])
tax_table(physeq_fungi_1)[, "Class"] <- gsub("_1", "", tax_table(physeq_fungi_1)[, "Class"])
tax_table(physeq_fungi_1)[, "Order"] <- gsub("_1", "", tax_table(physeq_fungi_1)[, "Order"])
tax_table(physeq_fungi_1)[, "Family"] <- gsub("_1", "", tax_table(physeq_fungi_1)[, "Family"])
tax_table(physeq_fungi_1)[, "Genus"] <- gsub("_1", "", tax_table(physeq_fungi_1)[, "Genus"])
tax_table(physeq_fungi_1)[, "Species"] <- gsub("_1", "", tax_table(physeq_fungi_1)[, "Species"])
tax_table(physeq_fungi_1)

# Remove extraneous columns
df_physeq_fungi_1 <- as.data.frame(tax_table(physeq_fungi_1))
df_physeq_fungi_1_edited <- subset(df_physeq_fungi_1, select = -c(High_level_taxonomy, HL_hit_percent_id, HL_hit_query_cover))
TAX_fungi_1 = tax_table(as.matrix(df_physeq_fungi_1_edited))
physeq_fungi_2 <- phyloseq(OTU_fungi, TAX_fungi_1, fastadata_fungi, META_fungi)

# Remove samples from other studies
physeq_fungi_equisetum <- prune_samples(sample_data(physeq_fungi_2)$Dataset == "Equisetum",physeq_fungi_2)
df_physeq_fungi_equisetum <- as.data.frame(sample_data(physeq_fungi_equisetum))
df_physeq_fungi_equisetum_edited <- subset(df_physeq_fungi_equisetum, select = c(Renamed, SampleID, Dataset, Origin, Sample_or_Control))
physeq_fungi_equisetum_edited <- phyloseq(OTU_fungi, TAX_fungi_1, fastadata_fungi, df_physeq_fungi_equisetum_edited)

# Save phyloseq object
save(physeq_fungi_equisetum_edited, file="equisetum/physeq_fungi_equisetum_edited.RData")