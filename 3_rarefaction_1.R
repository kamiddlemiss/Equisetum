library(tidyverse)

# Function to calculate rarefaction stats
RareStats <- function(ps.noncontam_edited){
  asv <- as.data.frame(ps.noncontam_edited@otu_table)
  meta <- as.data.frame(as.matrix(ps.noncontam_edited@sam_data))
  
  # Function to find outliers
  findoutlier <- function(x) {
    return(x < quantile(x, 0.25) - 1.5 * IQR(x) | x > quantile(x, 0.75) + 1.5 * IQR(x))
  }
  
  # Generate output dataframe with Good's coverage stats
  df_output <- asv %>%
    rownames_to_column("ASV_ID") %>%
    pivot_longer(-ASV_ID, names_to = "Sample_ID", values_to = "Seq_No") %>%
    group_by(Sample_ID) %>%
    summarize(Read_No = sum(Seq_No),
              Singleton_No = sum(Seq_No == 1),
              Goods = 100 * (1 - Singleton_No / Read_No)) %>%
    mutate(outlier = ifelse(findoutlier(log10(Read_No)), Read_No, NA)) %>%
    ungroup() %>%
    left_join(meta %>% rownames_to_column("Sample_ID"), by = "Sample_ID")
  
  return(df_output)
}

# Generate the rarefaction stats dataframe
rare_stats_df <- RareStats(ps.noncontam_edited)

# Function to plot rarefaction stats
PloRareStats <- function(dataframe){
  require(ggrepel)
  require(ggpubr)
  
  plot_output <- ggarrange(
    dataframe %>%
      ggplot(aes(x = Read_No)) +
      geom_histogram(binwidth = 5000, fill = "firebrick", color = "firebrick") +
      labs(title = "Histogram"),
    dataframe %>%
      ggplot(aes(x = Read_No)) +
      geom_histogram(binwidth = 1000, fill = "firebrick", color = "firebrick") +
      coord_cartesian(xlim = c(0, 10000)) +
      labs(title = "Histogram Zoom"),
    dataframe %>%
      ggplot(aes(x = Read_No, y = Goods)) +
      geom_point(shape = 1, color = "firebrick") +
      labs(title = "Good's Coverage"),
    dataframe %>%
      ggplot(aes(x = 1, y = Read_No)) +
      geom_jitter(shape = 1, color = "firebrick") +
      scale_y_log10() +
      labs(title = "Log10 jitter"),
    dataframe %>%
      ggplot(aes(x = 1, y = Read_No)) +
      geom_boxplot(color = "firebrick") +
      scale_y_log10() +
      geom_text_repel(
        data = filter(dataframe, !is.na(outlier)),
        mapping = aes(x = 1, y = Read_No, label = outlier),
        max.overlaps = 100,  # Increased max.overlaps to 100
        size = 3
      ) +
      labs(title = "Log10 boxplot"),
    dataframe %>%
      arrange(Read_No) %>%
      ggplot(aes(x = 1:nrow(.), y = Read_No)) +
      geom_bar(stat = "identity", color = "firebrick") +
      labs(title = "Ranked"),
    ncol = 3,
    nrow = 2,
    align = "hv",
    labels = c("A", "B", "C", "D", "E", "F")
  )
  
  # Directly print the plot within the function
  print(plot_output)
  
  return(plot_output)
}