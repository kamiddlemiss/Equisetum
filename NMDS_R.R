# perform Non-metric MultiDimensional Scaling (NMDS)
# based on https://uw.pressbooks.pub/appliedmultivariatestatistics/chapter/nmds/

library(phyloseq)
setwd("~/Desktop/")
load("b_rare_physeq_metal.RData")
rare_physeq_metal

library(vegan)
set.seed(765)
MDS_dat3 <- metaMDS(comm = t(otu_table(rare_physeq_metal)),
                    k = 3, # number of dimensions in solution; default = 2; 5 gets stress under 0.05, 3 is inflection point
                    engine = "monoMDS",
                   # maxit = 300,
                   # try = 40,
                   # trymax = 100,
                   # weakties = TRUE,
                   # model = "global",
                   # wascores = FALSE
                   )
save(MDS_dat3, file="./b_MDS_dat3")

# get more info
MDS_dat3$stress # the lower the better
gof <- goodness(object = MDS_dat3)
plot(
  MDS_dat3,
  display = "sites",
  type = "none")
points(
  MDS_dat3,
  display = "sites",
  cex = 2 * gof / mean(gof) ) # Sample units shown with larger circles account for more of the variation in the overall fit of these data.
stressplot(object = MDS_dat3)


### gather coordinates into a data frame
MDS.points <- vegan::scores(
  MDS_dat3,
  tidy = TRUE)

# subset sample data and save
f_eq_sites_points <- MDS.points[1:18,]
save(f_eq_sites_points, file="./f_eq_sites_points")

# plot samples and OTUs
library(ggplot2)
p <- MDS.points |>
  ggplot(aes(x = NMDS1, y = NMDS2)) +
  theme_bw() +
  theme(axis.title = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank())
p + geom_point()

# or plot just samples
plot(MDS_dat3, display = "sites")


# plotting with colors
sample_factor <- factor(sample_data(rare_physeq_metal)$Origin)
cols <- c('green','green4')
cols[sample_factor]
# plot
plot(MDS_dat3, type = 'n')
text(MDS_dat3, display = 'sites', col = cols[sample_factor])

# FUNGI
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
f_sig0.001_metal <- data.frame(f_Samples, f_Host, Al, Fe, Mg, Mn)
f_sig0.01_metal <- data.frame(f_Samples, Ca, Cr, Sr)
f_sig0.05_metal <- data.frame(f_Samples, Co, Cu, Ni, Zn)
f_sig0.1_metal <- data.frame(f_Samples, U)
# run envfit
f_0.001_metals <- envfit(MDS_dat3 ~ Al + Fe + Mg + Mn,
       data = f_sig0.001_metal, 
       permutations = 0)
f_0.01_metals <- envfit(MDS_dat3 ~ Ca + Cr + Sr,
                         data = f_sig0.01_metal, 
                         permutations = 0)
f_0.05_metals <- envfit(MDS_dat3 ~ Co + Cu + Ni + Zn,
                         data = f_sig0.05_metal, 
                         permutations = 0)
f_0.1_metals <- envfit(MDS_dat3 ~ U,
                         data = f_sig0.1_metal, 
                         permutations = 0)

# plot
plot(f_0.001_metals)
plot(f_0.01_metals)
plot(f_0.05_metals)
plot(f_0.1_metals)

# plot saved here via GUI

# BACTERIA
# Vectors
# create df of significant metal data as doubles
b_Samples <- sample_data(rare_physeq_metal)$X
# create vector vectors
# p < 0.001 Sr
Sr <- as.double(sample_data(rare_physeq_metal)$Sr)
# p < 0.01 Ca
Ca <- as.double(sample_data(rare_physeq_metal)$Ca)
# p < 0.05 Al, Fe, Mn
Al <- as.double(sample_data(rare_physeq_metal)$Al)
Fe <- as.double(sample_data(rare_physeq_metal)$Fe)
Mn <- as.double(sample_data(rare_physeq_metal)$Mn)
# p < 0.1 Mg, Se
Mg <- as.double(sample_data(rare_physeq_metal)$Mg)
Se <- as.double(sample_data(rare_physeq_metal)$Se)
# copper
Cu <- as.double(sample_data(rare_physeq_metal)$Cu)
# create df of vector vectors
b_sig0.001_metal <- data.frame(b_Samples, Sr)
b_sig0.01_metal <- data.frame(b_Samples, Ca)
b_sig0.05_metal <- data.frame(b_Samples, Al, Fe, Mn)
b_sig0.1_metal <- data.frame(b_Samples, Mg, Se)
b_nsig_metal <- data.frame(b_Samples, Cu)
# run envfit
b_0.001_metals <- envfit(MDS_dat3 ~ Sr,
                         data = b_sig0.001_metal, 
                         permutations = 0)
b_0.01_metals <- envfit(MDS_dat3 ~ Ca,
                        data = b_sig0.01_metal, 
                        permutations = 0)
b_0.05_metals <- envfit(MDS_dat3 ~ Al + Fe + Mn,
                        data = b_sig0.05_metal, 
                        permutations = 0)
b_0.1_metals <- envfit(MDS_dat3 ~ Mg + Se,
                       data = b_sig0.1_metal, 
                       permutations = 0)
b_ns_metals <- envfit(MDS_dat3 ~ Cu,
                       data = b_nsig_metal, 
                       permutations = 0)

# plot
plot(b_0.001_metals)
plot(b_0.01_metals)
plot(b_0.05_metals)
plot(b_0.1_metals)
plot(b_ns_metals)

# plot saved here via GUI