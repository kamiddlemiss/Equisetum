# Set working directory
setwd("~/Desktop/R/fungi/equisetum/")

# Designate which phyloseq object you want to work with (replace "YOUR_OBJECT_HERE" with name of your chosen phyloseq object)
ps_object <- (physeq_fungi_equisetum_edited)

# Remove common non-target taxa
ps_object <- subset_taxa(ps_object, Phylum!="Chloroplast")
ps_object <- subset_taxa(ps_object, Class!="Chloroplast")
ps_object <- subset_taxa(ps_object, Order!="Chloroplast")
ps_object <- subset_taxa(ps_object, Family!="Chloroplast")
ps_object <- subset_taxa(ps_object, Genus!="Chloroplast")
tax_table(ps_object)
ps_object <- subset_taxa(ps_object, Phylum!="Mitochondria")
ps_object <- subset_taxa(ps_object, Class!="Mitochondria")
ps_object <- subset_taxa(ps_object, Order!="Mitochondria")
ps_object <- subset_taxa(ps_object, Family!="Mitochondria")
ps_object <- subset_taxa(ps_object, Genus!="Mitochondria")
tax_table(ps_object)
ps_object <- subset_taxa(ps_object, Kingdom!="Anthophyta")
ps_object <- subset_taxa(ps_object, Kingdom!="Alveolata")
ps_object <- subset_taxa(ps_object, Kingdom!="Ichthyosporia")
ps_object <- subset_taxa(ps_object, Kingdom!="Protista")
ps_object <- subset_taxa(ps_object, Kingdom!="Metazoa")
ps_object <- subset_taxa(ps_object, Kingdom!="Rhizaria")
ps_object <- subset_taxa(ps_object, Kingdom!="Viridiplantae")
sort(unique(as.data.frame(tax_table(ps_object))$Kingdom))
ps_object

# Calculate number of reads per sample
df_ps_object <- as.data.frame(sample_data(ps_object))
# Assign number reads per sample to column "LibrarySize"
df_ps_object$LibrarySize <- sample_sums(ps_object)

# Order samples from least to most reads, assign order to column "Index"
df_ps_object <- df_ps_object[order(df_ps_object$LibrarySize),]
# Assign order of samples to column "Index"
df_ps_object$Index <- seq(nrow(df_ps_object))
df_ps_object

# Create plot to see how number of reads varies among samples
library(ggplot2)
ggplot(data=df_ps_object, aes(x=Index, y=LibrarySize)) + geom_point()

# Change phyloseq object name for downstream analysis
ps.noncontam_edited <- ps_object

# Save phyloseq object
save(ps.noncontam_edited, file="ps.noncontam_edited.RData")
