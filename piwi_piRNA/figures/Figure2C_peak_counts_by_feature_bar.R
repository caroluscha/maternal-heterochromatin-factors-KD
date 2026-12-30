# Organized from: raw/scripts/make_plots/piwipaper_Figure2C_peaks_features_TEclass_overlap_bar.R
# STATUS: reviewed (Dec 30, 2026)
# Input:  ../chip-seq/processed/peaks/<condition>_narrow/ peaks split by feature (ChIP 10) and TE family assignments (ChIP 11b)
library(dplyr)
library(data.table)
library(ggplot2)

### Directories ###
peaks_dir <- "../chip-seq/processed/peaks/"
out_dir <- "../plots/" 

## Variables 
TE_classes <- c("LINE",
              "LTR",
              "DNA",
              "RC")

features <- c( 
              "satel_assc", 
              "gene_assc", 
              
              "intergenic_assc")

genotypes <- c("control_master_emb_st4_H3K9me3_narrow",   
               "control_master_emb_st5_H3K9me3_narrow",
               "piwi_emb_st4_H3K9me3_narrow",
               "piwi_emb_st5_H3K9me3_narrow")

genotype_labels <- c("control_master_emb_st4_H3K9me3_narrow" = "Control Peaks\nStage 4", 
                     "control_master_emb_st5_H3K9me3_narrow" = "Control Peaks\nStage 5" ,  
                      "piwi_emb_st4_H3K9me3_narrow" = "piwi KD Peaks\nStage 4 ",
                      "piwi_emb_st5_H3K9me3_narrow" = "piwi KD Peaks\nStage 5 ")

feature_labels <- c("LINE"       = "LINE",
                    "LTR"        = "LTR",
                    "DNA"        = "DNA",
                    "RC"         = "RC",
                    "satel"      = "Satellite", 
                    "gene"       = "Gene", 
                    "intergenic" = "Intergenic")

feature_colors <- c("LINE"         = "darkgreen",
                    "LTR"       = "orange3",
                    "DNA"       = "steelblue",
                    "RC"        = "lightblue",
                   "satel"      = "#59C7EB", 
                   "gene"       = "firebrick", 
                   "intergenic" = "gray")
### Data Aggregation ###

# Initialize a single data.table to hold all data
master_tab <- data.table()

for (j in seq_along(genotypes)) {
  geno <- genotypes[j]
  peaks_geno_dir <- file.path(peaks_dir, geno)
  peak_files <- list.files(peaks_geno_dir, pattern = "_narrow_peaks.narrowPeak")
  for (i in seq_along(features)) {
    feature <- features[i]
    peak_file <- grep(feature, peak_files, value = T)
    peak_tab <- fread(file.path(peaks_geno_dir, peak_file))
    peak_num <- nrow(peak_tab)
    feature_name <- sub("_assc", "", feature)
    
    # Store the genotype alongside the feature and peak count
    tab <- data.table(
      genotype = geno, 
      feature = feature_name, 
      num_peaks = peak_num
    )
    master_tab <- rbind(master_tab, tab)
  
  
  }
  TE_class_overlap_file <- list.files(path = peaks_geno_dir, pattern = "_narrow_peaks_TE_fam_assigned.bed") 
  TE_class_overlap_tab <- fread(file.path(peaks_geno_dir, TE_class_overlap_file))
  TE_class_counts <- TE_class_overlap_tab[, .(num_peaks = .N), by = .(feature = V13)]
  TE_class_counts[, genotype := geno]
  setcolorder(TE_class_counts, c("genotype", "feature", "num_peaks"))
  master_tab <- rbind(master_tab, TE_class_counts)
}

totals_tab <- master_tab %>%
  group_by(genotype) %>%
  summarize(total_peaks = sum(num_peaks), .groups = 'drop')

### Plotting ###

# Create a single stacked bar plot
stacked_plot <- ggplot(master_tab, aes(x = genotype, y = num_peaks, fill = feature)) +
  # geom_col() is the shortcut for geom_bar(stat = "identity")
  geom_col(color = "white") + 
  
  # Add the raw peak numbers as text labels inside the stacks
  geom_text(
    aes(label = ifelse(num_peaks >= 1000, num_peaks, "")),
    position = position_stack(vjust = 0.5),
    size = 4,
    color = "black"
  ) +
  labs(
    y = "Number of Peaks",
    fill = "Feature"
  ) +
  geom_text(
    data = totals_tab,
    
    aes(x = genotype, y = total_peaks, label = paste0(total_peaks, " (Total Peaks)"), fill = NULL),
    vjust = -0.5,       # Pushes text just above the top of the bar
    fontface = "bold",
    size = 4.5
  ) +
  scale_x_discrete(labels = genotype_labels) +
  scale_fill_manual(
    values = feature_colors,
    labels = feature_labels
  ) +
  # Use a classic theme to bring back the axes (unlike theme_void)
  theme_classic() + 
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.9, 0.8),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 14),
    axis.ticks.y = element_blank(),
    axis.title.x = element_blank(),
    axis.text.y = element_blank(),
    axis.title.y = element_text(size = 18),
    axis.text =  element_text(size = 18)
    
    
    
    
  )

print(stacked_plot)

### Saving ###

# Renamed the output file to reflect the new plot type
plot_file <- "Figure2C_control_piwi_peaks_st4_st5_features_overlap_bar.pdf"
ggsave(file.path(out_dir, plot_file),
       plot = stacked_plot,
       width = 10, height = 6, units = "in", device = "pdf"
)

