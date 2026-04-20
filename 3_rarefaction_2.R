# Plot the rarefaction stats
plot_output <- PloRareStats(rare_stats_df)

# Check initial number of samples
cat("Initial number of samples:", nsamples(ps.noncontam_edited), "\n")

# Change # to desired threshold number of reads per sample to see effect of depth_level variable
ps.threshold_2000 <- prune_samples(sample_sums(ps.noncontam_edited) >= 2000, ps.noncontam_edited)
ps.threshold_2000

# Save phyloseq object containing only samples with above threshold number of reads
save(ps.threshold_2000, file="ps.threshold_2000.RData")

# Determine lowest sequencing depth after pruning to depth_level
min_depth <- min(colSums(otu_table(ps.threshold_2000)))
min_depth

# Define rarefaction function
rarefyData <- function(ps.noncontam_edited, depth_level) {
  require(vegan)
  
  # Filter out samples with fewer than depth_level reads
  physeq_filtered <- prune_samples(sample_sums(ps.noncontam_edited) >= depth_level, ps.noncontam_edited)
  
  # Convert OTU table to a dataframe
  otu_filtered <- otu_table(physeq_filtered)
  matrix_filtered <- as.matrix(otu_filtered)
  transposed_filtered <- t(matrix_filtered)
  otu_df <- as.data.frame(transposed_filtered)
  
  # Above code in one line
  #otu_df <- as.data.frame(t(as.matrix(otu_table(physeq_filtered))))
  # Original code
  #otu_df <- as.data.frame(as.matrix(otu_table(physeq_filtered)))
  
  # Perform rarefaction
  rarefied_otus <- vegan::rrarefy(otu_df, sample = min_depth)
  
  # Re-transpose otu_table
  rarefied_otus <- t(rarefied_otus)
  
  # Reassemble phyloseq object
  rarefied_physeq <- phyloseq(
    otu_table(as.matrix(rarefied_otus), taxa_are_rows = TRUE),
    physeq_filtered@sam_data,
    physeq_filtered@tax_table,
    physeq_filtered@refseq
  )
  
  # Prune any taxa or samples reduced to zero
  rarefied_physeq <- prune_taxa(taxa_sums(rarefied_physeq) > 0, rarefied_physeq)
  rarefied_physeq <- prune_samples(sample_sums(rarefied_physeq) > 0, rarefied_physeq)
  
  return(rarefied_physeq)
}

# Change # to desired depth_level to generate final phyloseq object
rare_physeq <- rarefyData(ps.noncontam_edited, 2000)
rare_physeq

# Check that all samples are rarefied to min_depth
min_depth
sample_sums(rare_physeq)

# Save phyloseq object
getwd()
save(rare_physeq, file="rare_physeq.RData")