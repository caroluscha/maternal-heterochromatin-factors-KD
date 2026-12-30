# Organized from: raw/piwi_chip/scripts/make_plots/RNAipaper_FigureS5_controls_hp1a_bon_sov_add_metagene.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ggplot2)

geno_groups <- c(
  "piwi_no_driver_emb_st5_H3K9me3",
  "nos_emb_st5_H3K9me3",
  "CanS_emb_st5_H3K9me3" , 
  "CG14438_emb_st5_H3K9me3",
  "Add_emb_st5_H3K9me3" ,
  "HP1a_emb_st5_H3K9me3" ,
  "bon_emb_st5_H3K9me3"
  
)

geno_groups_labels <- c(
  "piwi_no_driver_emb_st5_H3K9me3" ="UAS-piwi",
  "nos_emb_st5_H3K9me3" ="nos-Gal4",
  "CanS_emb_st5_H3K9me3" = "CanS", 
  "CG14438_emb_st5_H3K9me3" = "sov KD",
  "Add_emb_st5_H3K9me3" = "Add KD",
  "HP1a_emb_st5_H3K9me3" = "HP1a KD",
  "bon_emb_st5_H3K9me3" = "bon KD"
  
)
geno_colors <- c(
  "Add_emb_st5_H3K9me3" = "#E41A1C",
  "HP1a_emb_st5_H3K9me3" = "#377EB8",
  "bon_emb_st5_H3K9me3" = "#4DAF4A",
  "CG14438_emb_st5_H3K9me3" = "#984EA3",
  "CanS_emb_st5_H3K9me3" = "#FF7F00",
  "nos_emb_st5_H3K9me3" = "gold4",
  "piwi_no_driver_emb_st5_H3K9me3" = "steelblue"
)




# Peak set the metagene is centered on (same peaks as RNAi paper Figure 4A)
peaks <- "nos_emb_st5_H3K9me3"

### Directories ###
heatmatrix_dir <- paste0("../chip-seq/processed/heatmatrix/", peaks, "_narrow_heatmat/")
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = FALSE)

### Files ###
heatmat_files <- list.files(heatmatrix_dir, pattern = "_wind5kb_bin1bp.mat.gz")


metagene_tab_all <- data.table()

for (i in seq_along(geno_groups)) {
  geno <- geno_groups[i]
  print(geno)
  geno_heatmat_files <- grep(paste0(geno,"_enrich"), heatmat_files, value = TRUE)
  
  # Helper function to read, isolate signal, and sort each matrix
  process_mat <- function(pattern, cat_name) {
    file_path <- grep(pattern, geno_heatmat_files, value = TRUE)
    if (length(file_path) == 0) stop(paste("Missing file for", pattern))
    
    tab <- fread(file.path(heatmatrix_dir, file_path), skip = 1)
    
    # Assuming deepTools: drop the first 6 BED columns so we only cluster actual signal
    mat <- as.matrix(tab[, 7:ncol(tab)])
    
    # Calculate enrichment row means and sort from most to least
    row_means <- rowMeans(mat, na.rm = TRUE)
    mat <- mat[order(row_means, decreasing = TRUE), ]
    
    # Return the sorted matrix and a vector matching its length for the split category
    list(matrix = mat, category = rep(cat_name, nrow(mat)))
  }
  
  # Extract and sort standalone sections
  TE_data <- process_mat("TE_assc", "TE")
  gene_data <- process_mat("gene_assc", "Gene")
  
  # Extract sections destined for the "Other" lump
  satel_data <- process_mat("satel_assc", "Other")
  intergenic_data <- process_mat("intergenic_assc", "Other")
  
  # Bind the 'Other' category, calculate its unified row means, and sort
  other_mat <- rbind(intergenic_data$matrix, satel_data$matrix)
  other_means <- rowMeans(other_mat, na.rm = TRUE)
  other_mat <- other_mat[order(other_means, decreasing = TRUE), ]
  
  # Combine all three main blocks vertically
  final_mat <- rbind(TE_data$matrix, gene_data$matrix, other_mat)
  
  metagene_avg <- colMeans(final_mat)
  midpoint <- length(metagene_avg) %/% 2
  start_pos <- max(1, midpoint - 500)
  end_pos <- min(length(metagene_avg), midpoint + 500)
  metagene_avg_trimmed <- metagene_avg[start_pos:end_pos]
  
  metagene_tab <- data.table(Genotype = geno, 
                             position = seq(from = -500, length.out = length(metagene_avg_trimmed), by = 1),
                             meta_avg = metagene_avg_trimmed)
  
  metagene_tab_all <- rbind(metagene_tab_all, metagene_tab)
}

metagene_tab_all[, Genotype := factor(Genotype, levels = geno_groups)]

metagene_plot <- ggplot(metagene_tab_all, aes(x = position, y = meta_avg, color = Genotype)) +
  geom_line(linewidth = 1) +
  ylab("H3K9me3 enrichment") + 
  xlab("Position") +
  theme_classic() +
  scale_color_manual(
    values = geno_colors,
    labels = geno_groups_labels,
    name = "Genotype"
  ) +
  theme(
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.key.width = unit(2, "cm") # Widens the legend lines so dashed/dotted patterns are easier to see
  )

out_file <- "FigureS5_controls_hp1a_bon_sov_add_metagene.pdf"
ggsave(file.path(out_dir, out_file),
       plot = metagene_plot,
       width = 8, height = 6, units = "in", device = "pdf"
)
ggsave(file.path(out_dir, sub("\\.pdf$", ".png", out_file)),
       plot = metagene_plot,
       width = 8, height = 6, units = "in", device = "png", dpi = 300, bg = "white"
)




  
  
  
  
  
