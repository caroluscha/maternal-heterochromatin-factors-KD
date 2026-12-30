# Organized from: raw/scripts/make_plots/piwipaper_FigureS_control_st4_peaks_nos_piwi_h3_st4_enrich_heatmap.R
# STATUS: reviewed (Dec 30, 2026)
library(ComplexHeatmap)
library(data.table) 
library(circlize)
library(magick)   # used by ComplexHeatmap to rasterize the large heatmaps
setDTthreads(24)



feature_groups=c(
  "TE_assc",
  "satel_assc",
  "gene_assc",
  "intergenic_assc"
)

geno_groups <- c(
  "nos_emb_st4_H3",
  "piwi_emb_st4_H3"
)
geno_groups_labels <- c(
  "nos-Gal4 Stage 4 H3",
  "piwi KD Stage 4 H3"
)


peaks <- "control_master_emb_st4_H3K9me3"
genotype_name <- "nos_piwi_h3_st4"
peaks_name <- "Control Peaks for Stage 4 H3K9me3"
figure_name <- "FigureS5"
ver <- ""

### Directories ###
heatmatrix_dir <- paste0("../chip-seq/processed/heatmatrix/", peaks, "_narrow_heatmat/")
out_plots_dir <- "../plots/"
dir.create(out_plots_dir, showWarnings = FALSE)
peaks_dir <- paste0("../chip-seq/processed/peaks/", peaks, "_narrow/")   # possible phantom peak lists are saved here

### Files ###
heatmat_files <- list.files(heatmatrix_dir, pattern = "_wind5kb_bin1bp.mat.gz")

col_fun <- colorRamp2(c(-4, 0, 4), c("blue", "white", "red"))
line_cols <- c("TE" = "darkgreen",  "Gene" = "firebrick", "Other" = "gray30")

# User Defined Variables
wind_size <- 1000
order_wind_size <- 150
indent_bins <- 100 

# Possible phantom peaks: H3 enrichment averaged over the center window reaches the cutoff
phantom_wind_size <- 150
phantom_enrich_cutoff <- 0.5

# Initialize master variables to lock in the sorting order across all panels
ht_list <- NULL
master_row_names <- NULL
master_split_factor <- NULL
peak_name_lookup <- c()   # chr_start_end -> peak name (BED column 4), for the phantom peak lists

for (i in seq_along(geno_groups)) {
  geno <- geno_groups[i]
  geno_group_label <- geno_groups_labels[i]
  geno_heatmat_files <- grep(paste0(geno,"_enrich"), heatmat_files, value = TRUE)
  
  # Helper function to read, isolate signal, and sort each matrix
  process_mat <- function(pattern, cat_name) {
    file_path <- grep(pattern, geno_heatmat_files, value = TRUE)
    if (length(file_path) == 0) stop(paste("Missing file for", pattern))
    
    tab <- fread(file.path(heatmatrix_dir, file_path), skip = 1)
    
    # Create unique row names from BED coordinates (chr_start_end)
    region_ids <- paste(tab[[1]], tab[[2]], tab[[3]], sep = "_")
    peak_name_lookup[region_ids] <<- tab[[4]]
    
    # Drop the first 6 BED columns so we only cluster actual signal
    mat <- as.matrix(tab[, 7:ncol(tab)])
    
    # Assign the coordinates so ComplexHeatmap can align loci across panels
    rownames(mat) <- region_ids
    
    # 1. Subset matrix to the requested wind_size
    center_idx <- round(ncol(mat) / 2)
    half_wind <- floor(wind_size / 2)
    wind_start <- center_idx - half_wind + 1
    wind_end <- center_idx + half_wind
    mat <- mat[, wind_start:wind_end]
    
    # 2. Subset the sub-matrix to the requested order_wind_size to calculate row means
    new_center_idx <- round(ncol(mat) / 2)
    half_order_wind <- floor(order_wind_size / 2)
    order_start <- new_center_idx - half_order_wind + 1
    order_end <- new_center_idx + half_order_wind
    
    # Calculate enrichment row means using ONLY the central order window
    order_mat <- mat[, order_start:order_end]
    row_means <- rowMeans(order_mat, na.rm = TRUE)
    
    # Sort the full windowed matrix from most to least using the order window means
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
  
  # Bind the 'Other' category
  other_mat <- rbind(intergenic_data$matrix, satel_data$matrix)
  
  # Calculate 'Other' category's unified row means based on order_wind_size, and sort
  other_center_idx <- round(ncol(other_mat) / 2)
  other_half_order <- floor(order_wind_size / 2)
  other_order_start <- other_center_idx - other_half_order + 1
  other_order_end <- other_center_idx + other_half_order
  
  other_order_mat <- other_mat[, other_order_start:other_order_end]
  other_means <- rowMeans(other_order_mat, na.rm = TRUE)
  
  other_mat <- other_mat[order(other_means, decreasing = TRUE), ]
  other_cat <- rep("Other", nrow(other_mat))
  
  # Combine all three main blocks vertically
  final_mat <- rbind(TE_data$matrix, gene_data$matrix, other_mat)
  
  # Define the factor levels strictly 
  split_factor <- factor(
    c(TE_data$category, gene_data$category, other_cat), 
    levels = c("TE", "Gene", "Other")
  )
  
  # --- SYNCHRONIZATION BLOCK ---
  if (i == 1) {
    # For the first genotype (nos-Gal4), lock in the exact order and split factor
    master_row_names <- rownames(final_mat)
    master_split_factor <- split_factor
  } else {
    # For all subsequent genotypes, force the matrix and splits to match the first one perfectly
    final_mat <- final_mat[master_row_names, ]
    split_factor <- master_split_factor
  }
  # -----------------------------
  
  # --- POSSIBLE PHANTOM PEAKS ---
  # Mean H3 enrichment in the center phantom_wind_size bp of each peak
  ph_center <- round(ncol(final_mat) / 2)
  ph_half <- floor(phantom_wind_size / 2)
  ph_cols <- (ph_center - ph_half + 1):(ph_center + ph_half)
  center_means <- rowMeans(final_mat[, ph_cols], na.rm = TRUE)
  phantom_idx <- which(center_means >= phantom_enrich_cutoff)
  
  # Row names are chr_start_end; take start/end from the right since chr names can contain "_"
  ph_ids <- rownames(final_mat)[phantom_idx]
  phantom_tab <- data.table(
    chr = sub("_[0-9]+_[0-9]+$", "", ph_ids),
    start = as.integer(sub("^.*_([0-9]+)_[0-9]+$", "\\1", ph_ids)),
    end = as.integer(sub("^.*_", "", ph_ids)),
    peak_name = unname(peak_name_lookup[ph_ids]),
    category = as.character(split_factor[phantom_idx]),
    center_mean_enrich = round(center_means[phantom_idx], 3)
  )
  
  cat("\n", geno_group_label, ": ", nrow(phantom_tab), " of ", nrow(final_mat),
      " peaks have mean enrichment >= ", phantom_enrich_cutoff, " in the center ",
      phantom_wind_size, "bp (possible phantom peaks)\n", sep = "")
  print(table(factor(phantom_tab$category, levels = levels(split_factor))))
  
  phantom_file <- file.path(peaks_dir, paste0(peaks, "_peaks_", geno, "_enrich_possible_phantom_peaks.bed"))
  fwrite(phantom_tab, phantom_file, sep = "\t", col.names = FALSE)
  cat("Saved:", phantom_file, "\n")
  # ------------------------------
  
  profile_mat <- cbind(
    "TE"           = colMeans(TE_data$matrix, na.rm = TRUE),
    "Gene"         = colMeans(gene_data$matrix, na.rm = TRUE),
    "Other"        = colMeans(other_mat, na.rm = TRUE)
  )
  
  top_profile <- HeatmapAnnotation(
    Metaplot = anno_lines(
      profile_mat,
      gp = gpar(col = line_cols[colnames(profile_mat)], lwd = 2), 
      add_points = FALSE,                  
      height = unit(3, "cm"),
      ylim = c(-5, -1), 
      axis = (i == 1)
    ),
    show_annotation_name = FALSE
  )
  
  # Calculate the correct genomic distance label for the indented ticks
  edge_label_val <- (wind_size / 2) - indent_bins
  
  # Set positions: indented from left, exact center, indented from right
  col_positions <- c(indent_bins, round(ncol(final_mat) / 2), ncol(final_mat) - indent_bins)
  axis_labels <- c(paste0("-", edge_label_val, "bp"), "0", paste0("+", edge_label_val, "bp"))
  
  bottom_axis <- HeatmapAnnotation(
    axis_ticks = anno_mark(
      at = col_positions,
      labels = axis_labels,
      which = "column",
      side = "bottom",
      labels_rot = 45,
      labels_gp = gpar(fontsize = 10),
      link_height = unit(2, "mm") 
    ),
    show_annotation_name = FALSE
  )
  
  # Build the heatmap for this specific genotype
  ht <- Heatmap(
    final_mat,
    name = geno,  
    column_title = geno_group_label,          
    row_split = split_factor,
    show_heatmap_legend = FALSE,
    cluster_rows = FALSE,      
    cluster_columns = FALSE, 
    show_row_names = FALSE,
    show_column_names = FALSE,
    col = col_fun,
    border = TRUE,
    row_title_rot = 0,
    bottom_annotation = bottom_axis,
    top_annotation = top_profile
  )
  
  # Append to the master list for side-by-side horizontal stacking
  if (is.null(ht_list)) {
    ht_list <- ht
  } else {
    ht_list <- ht_list + ht
  }
}

lgd_lines <- Legend(
  labels = names(line_cols),             
  title = "Region\nProfile", 
  type = "lines", 
  legend_gp = gpar(col = unname(line_cols), lwd = 2),
  ncol = 1,
  title_gp = gpar(fontsize = 14, fontface = "bold"), 
  labels_gp = gpar(fontsize = 12) 
)

lgd_color <- Legend(
  col_fun = col_fun, 
  title = "H3K9me3\nenrichment", 
  direction = "vertical",
  title_gp = gpar(fontsize = 14, fontface = "bold"),
  labels_gp = gpar(fontsize = 12)
)

packed_legends <- packLegend(
  lgd_lines, lgd_color,  
  direction = "vertical"
)
# Draw and optionally save
out_name <- paste0(figure_name, "_", peaks, "_peaks", "_", genotype_name, "_enrich_heatmap", ver)
draw_final <- function() {
  draw(ht_list, 
       column_title = peaks_name,            # <-- Adds the overall top title
       column_title_gp = gpar(fontsize = 16, fontface = "bold"),
       padding = unit(c(1, 1, 1, 1), "mm"),      
       annotation_legend_list = packed_legends,   # Pass the packed legends
       annotation_legend_side = "right")
}

pdf(file.path(out_plots_dir, paste0(out_name, ".pdf")), width = 7, height = 6)
draw_final()
dev.off()

png(file.path(out_plots_dir, paste0(out_name, ".png")), width = 7, height = 6, units = "in", res = 300)
draw_final()
dev.off()







