# background info resources:
# https://bioconductor.org/packages//release/bioc/vignettes/SummarizedExperiment/inst/doc/SummarizedExperiment.html
# https://waldronlab.io/lefser/articles/lefser.html
# https://www.statology.org/linear-discriminant-analysis/

# load phyloseq object
library(phyloseq)
setwd("~/Desktop")
load("b_rare_physeq_metal.RData")
rare_physeq_metal

# https://yiluheihei.github.io/microbiomeMarker/reference/run_lefse.html
# Assigned copper levels to either high or low. If I use this, I want lowest taxa_rank.
# I am pretty sure I want to use rarefied data and not normalize the data further or transform abundances.
library(microbiomeMarker)
reslist <- list()
for (r in 1:10){ # for loop to run analysis 10 times to compare results
res <- run_lefse(
  ps = rare_physeq_metal,
  group = "Origin",
  subgroup = "Cu_levels",
  taxa_rank = "none", # use Species for fungi, Genus for bacteria
  transform = "identity",
  norm = "none",
  norm_para = list(),
  kw_cutoff = 0.05,
  lda_cutoff = 2,
  bootstrap_n = 30,
  bootstrap_fraction = 2/3,
  wilcoxon_cutoff = 0.05,
  multigrp_strat = FALSE,
  strict = c("0", "1", "2"),
  sample_min = 10,
  only_same_subgrp = FALSE,
  curv = FALSE
)

reslist[[r]] <- marker_table(res)
}

# copied reslist into excel to clean up data

# barplot
b_res <- read.csv("lefse_results.csv", header = FALSE)

barplot(b_res$V2, horiz = TRUE, xlab ="LDA Effect Size",
        main ="Bacteria Taxa Enriched in High Copper Root Samples")
