# Organized from: raw/scripts/make_plots/RNAipaper_Figure3B_TE_enrich_heat.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ComplexHeatmap)
library(circlize)
library(grid)

### Directories ###
enrich_dir <- "../chip-seq/processed/enrich/featcounts/"
anno_dir <- "../../reference/annotations/"
out_dir <- "../plots/"

### Files ###

TE_list_file <- "dmel_TE_list_table.txt"
enrich_files <- list.files(enrich_dir, pattern = "_H3K9me3_featcounts_repeat_chip_avg.enrich4")
out_file <- "Figure3B_nos_hp1a_sov_bon_add_TE_h3k9me3_enrich_heat.pdf"

### Open Files ###
TE_list_tab <- fread(file.path(anno_dir ,TE_list_file))

### Define Variables ###
TE_list <- TE_list_tab$TE

group_colors <- c("LTR" = "darkgreen", 
                  "DNA" = "steelblue",
                  "LINE" = "orange3",
                  "RC" = "lightblue")

chip_groups <- c(
  "nos_emb_st5_H3K9me3", 
  "HP1a_emb_st5_H3K9me3",
  "bon_emb_st5_H3K9me3",
  "CG14438_emb_st5_H3K9me3",
  "Add_emb_st5_H3K9me3"
)
col_labels <- c(
  "nos-Gal4 Stage 5",
  "HP1a KD Stage 5",
  "bon KD Stage 5",
  "sov KD Stage 5",
  "Add KD Stage 5"
)

TE_enrich_tab <- fread(file.path(enrich_dir, enrich_files[1]))[V1 %in% TE_list][,1]

for (i in seq_along(chip_groups)) {
  chip_group <- chip_groups[i]
  enrich_file <- grep(chip_group, enrich_files, value = T)
  group_enrich_tab <- fread(file.path(enrich_dir, enrich_file))[V1 %in% TE_list]
  
  TE_enrich_tab <- TE_enrich_tab[,(chip_group) := group_enrich_tab$V4]
  
}

enrich_mat <- as.matrix(TE_enrich_tab[,-1])
rownames(enrich_mat) <- TE_enrich_tab$V1
col_fun <- colorRamp2(
  breaks = c(-4, 0, 4),
  colors = c("blue", "white", "red")
)

TE_categories <- TE_list_tab$Class[match(rownames(enrich_mat), TE_list_tab$TE)]

top_anno <- HeatmapAnnotation(
  # 2. COLUMN LABELS (Draws in the middle)
  labels = anno_text(
    col_labels,
    rot = 45,
    just = c(0, 1), # (Using the tweak from earlier to shift left)
    gp = gpar(fontsize = 12),
    location = unit(0.1, "npc") - unit(2, "mm")
  ),
  
  # 3. BOXPLOT (Draws closest to the heatmap)
  dist_boxplot = anno_boxplot(
    enrich_mat, 
    gp = gpar(fill = "#CCCCCC"),
    annotation_height = unit(4, "cm"),
    ylim = c(-2, 4),
    outline = F
  ),
  # Colors for the Group bar

  # Controls the names on the left side
  annotation_name_side = "left",        
  annotation_name_gp = list(
    Group = gpar(fontsize = 10, fontface = "bold"),
    labels = gpar(fontsize = 0) # Keeps the "labels" text hidden
  ),
  show_annotation_name = FALSE,
  height = unit(6.5, "cm")
)

row_anno_heat <- rowAnnotation(
  `TE Class` = TE_categories,           
  col = list(`TE Class` = group_colors),
  show_annotation_name = F,
  #annotation_name_side = "top"
  annotation_legend_param = list(
    `TE Class` = list(
      direction = "horizontal",
      nrow = 1,
      title_position = "leftcenter", # Aligns title nicely with horizontal keys
      
      # Match the title size to your main legend
      title_gp = gpar(fontsize = 12, fontface = "bold"), 
      
      # Increase label text size
      labels_gp = gpar(fontsize = 10),                   
      
      # Increase the size of the colored squares (keys)
      grid_height = unit(8, "mm"),                       
      grid_width = unit(8, "mm")                         
    )
  ))

hmap <- Heatmap(
  enrich_mat,
  col = col_fun,
  cluster_columns = FALSE,
  cluster_rows = TRUE,
  show_column_names = F,  # turn off default labels
  top_annotation = top_anno,
  row_names_gp = gpar(fontsize = 7),# custom labels
  #bottom_annotation = bottom_anno,
  #column_names_rot = 45,
  left_annotation = row_anno_heat,
  heatmap_legend_param = list(
    at = c(-4, 0, 4),
    labels = c("-4", "0", "4"),
    color_bar = "continuous",
    direction = "horizontal",
    legend_width = unit(6, "cm"),
    title = "H3K9me3 enrichment",
    title_gp = gpar(fontsize = 12, fontface = "bold")
  )
)
hmap
pdf(file.path(out_dir, out_file), width = 6, height = 16)
draw(hmap, heatmap_legend_side = "bottom",
     padding = unit(c(1, 1, 1, 6), "mm"))
dev.off()

