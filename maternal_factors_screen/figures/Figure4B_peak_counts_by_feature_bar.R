# Organized from: raw/scripts/make_plots/RNAipaper_Figure4B_peaks_features_TEclass_overlap_bar.R
# STATUS: reviewed (Dec 30, 2026)
# Input:  ../chip-seq/processed/peaks/<condition>_narrow/ peaks split by feature (ChIP 11) and TE family assignments (ChIP 12b)
library(dplyr)
library(data.table)
library(ggplot2)

### Directories ###
peaks_dir <- "../chip-seq/processed/peaks/"
out_dir <- "../plots/" 

### Files ###

### Open Files ###
## Variables 
features <- c( 
              "satel_assc", 
              "gene_assc", 
              
              "intergenic_assc")

genotypes <- 
  c("nos_emb_st5_H3K9me3_narrow", 
  "HP1a_emb_st5_H3K9me3_narrow",
  "bon_emb_st5_H3K9me3_narrow",
  "CG14438_emb_st5_H3K9me3_narrow",
  "Add_emb_st5_H3K9me3_narrow"
) 

genotype_labels <- c("nos_emb_st5_H3K9me3_narrow" = "nos-Gal4\nPeaks", 
                       "HP1a_emb_st5_H3K9me3_narrow" = "HP1a KD\nPeaks",
                       "bon_emb_st5_H3K9me3_narrow" = "bon KD\nPeaks",
                       "CG14438_emb_st5_H3K9me3_narrow" = "sov KD\nPeaks",
                       "Add_emb_st5_H3K9me3_narrow" = "Add KD\nPeaks"
                     ) 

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
  peak_files <- list.files(peaks_geno_dir, pattern = "_narrow_peaks.narrowPeak") %>% 
    grep(pattern = "summit.bed", invert = T, value = T) %>% 
    grep(pattern = "_merged_", invert = T, value = T)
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

totals_tab <- rbindlist(lapply(genotypes, function(geno) {
  peak_file <- file.path(peaks_dir, geno, paste0(geno, "_peaks.narrowPeak"))
  data.table(
    genotype    = geno,
    total_peaks = nrow(fread(peak_file, header = FALSE))
  )
}))
totals_tab[,genotype := factor(genotype, levels = genotypes)]
master_tab[, genotype := factor(genotype, levels = genotypes)]
# Height of each stacked bar (sum of segments), used only to position the label
bar_heights <- master_tab[, .(bar_height = sum(num_peaks)), by = genotype]
totals_tab <- merge(totals_tab, bar_heights, by = "genotype")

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
    
    aes(x = genotype, y = bar_height, label = paste0(total_peaks, " (Total Peaks)"), fill = NULL),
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
plot_file <- "Figure4B_nos_hp1a_bon_sov_add_peaks_st5_features_overlap_bar.pdf"
ggsave(file.path(out_dir, plot_file),
       plot = stacked_plot,
       width = 10, height = 6, units = "in", device = "pdf"
)

