# adapted from Ashlynn's 2022fungi.R script

library(phyloseq)
library(tidyverse)
library(data.table)

# load ps object
setwd("~/Desktop/")
load("eq_b_rare_physeq.RData")

# hard code in transect number
Transect <- c(2,2,2,3,3,3,3,3,3,1,1,1,1,1,1,2,2,2)

# convert phyloseq object metadata to data frame
rare_meta <- as.data.frame(sample_data(rare_physeq))

# add transect vector to data frame
rare_meta_t <- cbind(rare_meta,Transect)

# concatenate transect and origin into new column
rare_meta_t$label <- paste(rare_meta_t$Origin, rare_meta_t$Transect)

# update metadata of phyloseq object
rare_physeq@sam_data <- sample_data(rare_meta_t)

# magic
rare_physeq_mapping <- rare_physeq %>%
  tax_glom(taxrank = "Genus") %>%                     # agglomerate at Genus level
  transform_sample_counts(function(x) {x/sum(x)} ) %>% # Transform to rel. abundance
  psmelt() %>%                                         # Melt to long format                       # Filter out low abundance taxa
  arrange(Genus)           # Sort data frame alphabetically by Genus

# set low abundance to "Other"
rare_physeq_dt <- data.table(rare_physeq_mapping)
rare_physeq_dt
rare_physeq_dt[(Abundance <= 0.04), Genus:= "Other"]
rare_physeq_dt

# create stacked bar plot
Bar_object= ggplot(rare_physeq_dt, aes(x = Sample, y = Abundance, fill = Genus)) + 
  #facet_wrap(~Origin, strip.position = "bottom") +
  theme(axis.text.x = element_text(angle = 90))+
  geom_bar(stat = "identity") +
  # Remove x axis title
  theme(axis.title.x = element_blank()) + 
  theme(legend.key.height = unit(0.15, "cm"), legend.key.width = unit(0.25, "cm")) +
  theme(legend.title = element_text(size = 8, face = "bold"), legend.text = element_text(size = 12)) +
  theme(strip.text.x = element_text(size = 0, face = "bold")) +
  theme(axis.text.x = element_text(size = 10, angle = 90, vjust = 0.5, hjust = 1)) +
  theme(plot.title = element_text(size = 14, hjust = 0.5)) +
  ggtitle("Bacteria")+
  theme_classic()+
  theme(axis.text.x = element_text(size = 10, angle = 90, vjust = 0.5, hjust = 1)) +
  theme(axis.title = element_text(angle = 0, size = 8, face = "bold")) +
  theme(legend.position="right")+
  guides(fill = guide_legend(reverse = FALSE, keywidth = 1, keyheight = .3)) +
  ylab("Relative Abundance (Genera > 4%) \n") +
  xlab("")
plot(Bar_object)

#ggsave("~/Desktop/Equisetum_plots/bacteria_split_barplot.png")