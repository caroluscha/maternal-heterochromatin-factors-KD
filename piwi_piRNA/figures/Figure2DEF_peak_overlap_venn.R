# Organized from: raw/scripts/make_plots/piwipaper_Figure2DEF_overlap_peaks_venn.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ggplot2)
library(VennDiagram)
library(grid)
library(gridExtra)

genotypes <- c("control_master_emb_st4_H3K9me3_narrow",   
               "control_master_emb_st5_H3K9me3_narrow", 
               "piwi_emb_st4_H3K9me3_narrow", 
               "piwi_emb_st5_H3K9me3_narrow")

### Directories ###
peaks_dir <- "../chip-seq/processed/peaks/"
overlap_peaks_dir <- "../chip-seq/processed/peaks/peaks_overlap/"
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = F)

### Files ###

#Overlap files#
con_st4_st5_overlap_file <- "control_master_emb_st4_H3K9me3_control_master_emb_st5_H3K9me3_overlap_narrow_peaks.narrowPeak"
con_piwi_st4_overlap_file <- "control_master_emb_st4_H3K9me3_piwi_emb_st4_H3K9me3_overlap_narrow_peaks.narrowPeak"
piwi_st4_st5_overlap_file <- "piwi_emb_st4_H3K9me3_piwi_emb_st5_H3K9me3_overlap_narrow_peaks.narrowPeak"

#Peak files#
con_st4_peaks_file <- "control_master_emb_st4_H3K9me3_narrow_peaks.narrowPeak"
con_st5_peaks_file <- "control_master_emb_st5_H3K9me3_narrow_peaks.narrowPeak"
piwi_st4_peaks_file <- "piwi_emb_st4_H3K9me3_narrow_peaks.narrowPeak"
piwi_st5_peaks_file <- "piwi_emb_st5_H3K9me3_narrow_peaks.narrowPeak"

### Overlap numbers ###
con_st4_st5_overlap_num <- nrow(fread(file.path(overlap_peaks_dir, con_st4_st5_overlap_file)))
con_piwi_st4_overlap_num <- nrow(fread(file.path(overlap_peaks_dir, con_piwi_st4_overlap_file)))
piwi_st4_st5_overlap_num <- nrow(fread(file.path(overlap_peaks_dir, piwi_st4_st5_overlap_file)))

### Total peak numbers ###
con_st4_peaks_num <- nrow(fread(file.path(peaks_dir, genotypes[1], con_st4_peaks_file)))
con_st5_peaks_num <- nrow(fread(file.path(peaks_dir, genotypes[2], con_st5_peaks_file)))
piwi_st4_peaks_num <- nrow(fread(file.path(peaks_dir, genotypes[3], piwi_st4_peaks_file)))
piwi_st5_peaks_num <- nrow(fread(file.path(peaks_dir, genotypes[4], piwi_st5_peaks_file)))

### Custom Functions for Plotting ###

# Extract legend helper function
get_legend <- function(myggplot){
  tmp <- ggplot_gtable(ggplot_build(myggplot))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  legend <- tmp$grobs[[leg]]
  return(legend)
}

# Master function to draw Venn, create legend, combine, and (optionally) save
make_venn_plot <- function(area1, area2, cross_area, cat_names, colors, out_file = NULL) {
  
  # 1. Create Venn diagram without text labels
  venn_obj <- draw.pairwise.venn(
    area1 = area1,          
    area2 = area2,          
    cross.area = cross_area,     
    category = c("", ""),             
    fill = colors,
    scaled = TRUE,       
    euler.d = TRUE,      
    cex = 3.5,
    margin = 0
  )
  
  # 2. Create dummy plot for the bottom legend
  dummy_data <- data.frame(
    Category = factor(cat_names, levels = cat_names), 
    x = 1, y = 1
  )
  
  dummy_plot <- ggplot(dummy_data, aes(x = x, y = y, fill = Category)) +
    geom_point(shape = 22, size = 8) +  
    scale_fill_manual(values = colors) +
    theme_void() +                      
    theme(
      legend.position = "bottom",       
      legend.title = element_blank(),
      legend.text = element_text(size = 18),
      plot.margin = margin(t = -60, r = 0, b = 0, l = 0, unit = "pt")
    )
  
  bottom_legend <- get_legend(dummy_plot)
  
  # 3. Combine them vertically
  combined_plot <- arrangeGrob(
    gTree(children = venn_obj), 
    bottom_legend,                  
    nrow = 2,                           
    heights = c(0.9, 0.1)                  
  )
  
  # 4. Save if a filename was provided
  if (!is.null(out_file)) {
    pdf(out_file, width = 6, height = 6)
    grid.newpage()
    grid.draw(combined_plot)
    dev.off()
  }
  
  return(combined_plot)
}

### Making Venn Diagrams of peak overlaps ###

# control vs piwi stage 4
con_piwi_st4_venn_out <- file.path(out_dir, "Figure2D_control_st4_vs_piwi_st4_peaks_venn.pdf")
con_piwi_st4_venn <- make_venn_plot(piwi_st4_peaks_num, con_st4_peaks_num, con_piwi_st4_overlap_num,
                                    c("piwi KD St4 Peaks", "Control St4 Peaks"), c("pink", "cyan3"), con_piwi_st4_venn_out)

# control stage 4 vs stage 5
con_st4_st5_venn_out <- file.path(out_dir, "Figure2E_control_st4_vs_st5_peaks_venn.pdf")
con_st4_st5_venn <- make_venn_plot(con_st5_peaks_num, con_st4_peaks_num, con_st4_st5_overlap_num,
                                   c("Control St5 Peaks", "Control St4 Peaks"), c("skyblue", "cyan3"), con_st4_st5_venn_out)

# piwi stage 4 vs stage 5
piwi_st4_st5_venn_out <- file.path(out_dir, "Figure2F_piwi_st4_vs_st5_peaks_venn.pdf")
piwi_st4_st5_venn <- make_venn_plot(piwi_st4_peaks_num, piwi_st5_peaks_num, piwi_st4_st5_overlap_num,
                                    c("piwi KD St4 Peaks", "piwi KD St5 Peaks"), c("pink", "lavender"), piwi_st4_st5_venn_out)


