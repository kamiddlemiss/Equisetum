library(ggordiplots)
library(phyloseq)
setwd("~/Desktop")

# FUNGI

# ordination
load("./f_MDS_dat3")
MDS_dat3
# metal data
load("f_rare_physeq_metal.RData")
rare_physeq_metal

# Vectors
# create df of significant metal data as doubles
f_Samples <- sample_data(rare_physeq_metal)$Renamed
f_Host <- sample_data(rare_physeq_metal)$Origin
# create vector vectors (converts data to numbers)
# p < 0.001 Al, Fe, Mg, Mn
Al <- as.double(sample_data(rare_physeq_metal)$Al)
Fe <- as.double(sample_data(rare_physeq_metal)$Fe)
Mg <- as.double(sample_data(rare_physeq_metal)$Mg)
Mn <- as.double(sample_data(rare_physeq_metal)$Mn)
# p < 0.01 Ca, Cr, Sr
Ca <- as.double(sample_data(rare_physeq_metal)$Ca)
Cr <- as.double(sample_data(rare_physeq_metal)$Cr)
Sr <- as.double(sample_data(rare_physeq_metal)$Sr)
# p < 0.05 Co, Cu, Ni, Zn
Co <- as.double(sample_data(rare_physeq_metal)$Co)
Cu <- as.double(sample_data(rare_physeq_metal)$Cu)
Ni <- as.double(sample_data(rare_physeq_metal)$Ni)
Zn <- as.double(sample_data(rare_physeq_metal)$Zn)
# p < 0.1 U
U <- as.double(sample_data(rare_physeq_metal)$U)
# create df of vector vectors
#f_sig0.001_metal <- data.frame(Al, Fe, Mg, Mn)
#colnames(f_sig0.001_metal) <- c("Al***", "Fe***", "Mg***", "Mn***")
#f_sig0.01_metal <- data.frame(Ca, Cr, Sr)
#colnames(f_sig0.01_metal) <- c("Ca**", "Cr**", "Sr**")
#f_sig0.05_metal <- data.frame(Co, Cu, Ni, Zn)
#colnames(f_sig0.05_metal) <- c("Co*", "Cu*", "Ni*", "Zn*")


f_metal_vectors <- data.frame(f_Samples, f_Host, Al, Fe, Mg, Mn, Ca, Cr, Sr, Co, Cu, Ni, Zn)
#colnames(f_metal_vectors) <- c("Sample", "Origin", "Al***", "Fe***", "Mg***", "Mn***", "Ca**", "Cr**", "Sr**", "Co*", "Cu*", "Ni*", "Zn*")



# plot
# useful resources
# https://cran.r-project.org/web/packages/ggordiplots/vignettes/Modifying_Plots_Made_with_ggordiplots.html
# https://stackoverflow.com/questions/14711470/plotting-envfit-vectors-vegan-package-in-ggplot2
# vectors
metal_vectors <- gg_envfit(ord=MDS_dat3, env=f_metal_vectors, groups=f_Host, arrow.col="black", pt.size = 3, alpha = 1) 
mv_plot <- metal_vectors$plot

#ggsave("./Equisetum_plots/F_vectors_gg.png")

##  95% CI with labels 
CI <- gg_ordiplot(
  ord=MDS_dat3,
  groups=f_Host,
  scaling = 1,
  choices = c(1, 2),
  kind = c("sd", "se", "ehull"),
  conf = 0.7,
  show.groups = "all",
  ellipse = TRUE,
  label = TRUE,
  hull = FALSE,
  spiders = FALSE,
  pt.size = 3,
  plot = FALSE
)

#CI$plot

mv_plot +
  # confidence intervols
  geom_path(data = CI$df_ellipse, aes(x = x, y = y, color = Group), show.legend = FALSE) +
  annotate("text", x=-0.37, y=-0.37, label= "Stress = 0.070")

ggsave("./Equisetum_plots/F_metals_70CI_gg.png")

# bubble plot
bubb <- gg_ordibubble(ord=MDS_dat3, env=f_metal_vectors$`Cu`, var.label="Cu", groups=f_Host)
ggsave("./Equisetum_plots/F_Cu_gg.png")


# BACTERIA

# ordination
load("./b_MDS_dat3")
MDS_dat3
# metal data
load("b_rare_physeq_metal.RData")
rare_physeq_metal
rare_meta <- sample_data(rare_physeq_metal)
rare_meta_metal <- rare_meta[,5:29]
# convert to numeric
metals_num <- type.convert(rare_meta_metal, as.is =TRUE)

b_Samples <- rare_meta$X
b_Host <- rare_meta$Origin

b_metal_vectors <- data.frame(b_Samples, b_Host, metals_num$Sr, metals_num$Ca, metals_num$Al, metals_num$Fe, metals_num$Mn, metals_num$Cu)
colnames(b_metal_vectors) <- c("Sample", "Origin", "Sr***", "Ca**", "Al*", "Fe*", "Mn*", "Cu")

# plot
# vectors
metal_vectors <- gg_envfit(ord=MDS_dat3, env=b_metal_vectors, groups=b_Host, arrow.col="black", pt.size = 3, alpha = 1)
mv_plot <- metal_vectors$plot
#ggsave("./Equisetum_plots/b_vectors_gg.png")

##  95% CI with labels 
CI <- gg_ordiplot(
  ord=MDS_dat3,
  groups=b_Host,
  scaling = 1,
  choices = c(1, 2),
  kind = c("sd", "se", "ehull"),
  conf = 0.7,
  show.groups = "all",
  ellipse = TRUE,
  label = TRUE,
  hull = FALSE,
  spiders = FALSE,
  pt.size = 3,
  plot = TRUE
)

mv_plot +
  # confidence intervals
  geom_path(data = CI$df_ellipse, aes(x = x, y = y, color = Group), show.legend = FALSE) +
  # add stress value
  annotate("text", x=-0.9, y=-0.7, label= "Stress = 0.072")

ggsave("./Equisetum_plots/b_metal_70CI_gg.png")

# bubble plot
gg_ordibubble(ord=MDS_dat3, env=b_metal_vectors$`Cu`, var.label="Cu", groups=b_Host)
ggsave("./Equisetum_plots/b_Cu_gg.png")




######################
# or plot with ggplot
library(ggordiplots)
gg_envfit(
  MDS_dat3,
  env = f_sig0.1_metal[ , "U"],
  alpha = 1)

# rotate ordination so that it aligns with vector
MDS_dat3_rotated <- MDSrotate(
  object = MDS_dat3,
  vec = Fe
)

# plot rotated ordination and check that it aligns with vector
plot(MDS_dat3_rotated,
     display = "sites")
# run envfit, plot vector
plot(envfit(MDS_dat3_rotated ~ Fe + Ni + Zn,
            data = sig_metal, 
            permutations = 0))

# ideas from lab meeting:
# make ns vectors dashed, thickness indicates more significant
# add stress R2 value to corner
# change scales to remove white space
# replace "sample..." with big dots
# show transect, etc.
# 95% CI ovals

# indicator species analysis: https://uw.pressbooks.pub/appliedmultivariatestatistics/chapter/isa/