library(ggplot2)

# read in dataset
ds <- read.csv("~/Desktop/Roots.csv", header = TRUE)

# convert concentration column to double
conc <- as.double(ds[,6])

# add conc column to ds
ds <- cbind(ds, conc)

# separate dataset by metal
sd <- split(ds, ds$metal)

# name copper dataset
Cu <- sd$Cu

# generate boxplot
ggplot(data=Cu, mapping=aes(x=label, y=conc))+
  geom_boxplot()+
  labs(title="Copper")

ggsave("~/Desktop/Equisetum_plots/copper.png")

# ANOVA
for (l in 1:length(sd)){
anova <- aov(conc ~ Host + Transect + Host*Transect, data = sd[[l]])
print(sd[[l]]$metal[1])
print(summary(anova))
}

# get data for metals of interest
imp_met <- sample_data(rare_physeq_metal)[,c(7,11,13:16,18,19,22,25,28)]

# line plot
ds$Analyte.Name == c("Al 396.153", "Ca 317.933")


