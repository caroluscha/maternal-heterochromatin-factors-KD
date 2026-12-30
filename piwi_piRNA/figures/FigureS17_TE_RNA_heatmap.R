# Figure S17: TE RNA abundance (log2 TPM) across ovaries and staged embryos, driver controls and piwi KD
# Input:  ../../reference/tables/nos_piwi_TE_TPM_TEgeno_gene_sum_norm_avg.txt (RNA-seq 06a)
#         ../../reference/annotations/dmel_TE_list_table.txt (TE class side bar)
# Output: ../plots/FigureS17_nos_piwi_TE_express_TPM_TEgeno_heat.pdf
library(data.table)
library(ComplexHeatmap)
library(circlize)
library(grid)

### Directories ###
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"
out_dir <- "../plots/"

### Files ###
TPM_file <- "nos_piwi_TE_TPM_TEgeno_gene_sum_norm_avg.txt"
TE_list_file <- "dmel_TE_list_table.txt"
out_file <- "FigureS17_nos_piwi_TE_express_TPM_TEgeno_heat.pdf"


### Open Files ###
TPM_tab <- fread(file.path(tables_dir, TPM_file))
setnames(TPM_tab, "Geneid", "TE")
TE_list_tab <- fread(file.path(anno_dir ,TE_list_file))

### Define Variables ###

group_colors <- c("LTR" = "darkgreen", 
                  "DNA" = "steelblue",
                  "LINE" = "orange3",
                  "RC" = "lightblue")


express_groups <- c("nos_ova", "nos_emb_st2_3", "nos_emb_st4E",  "nos_emb_st4L",  "nos_emb_st5E",  "nos_emb_st5L",  
                     "piwi_ova", "piwi_emb_st2_3", "piwi_emb_st4E",  "piwi_emb_st4L") 
genotype_groups <- factor(
  ifelse(grepl("nos", express_groups), "nos-Gal4", "piwi KD"), 
  levels = c("nos-Gal4", "piwi KD") # Keeps them in the correct left-to-right order
)

col_labels <- c("Ovaries", "Embryo St2/3", "Embryo St4 Early", "Embryo St4 Late", "Embryo St5 Early", "Embryo St5 Late",
                  "Ovaries", "Embryo St2/3", "Embryo St4 Early", "Embryo St4 Late")



TPM_mat <- as.matrix(TPM_tab[,..express_groups])
rownames(TPM_mat) <- TPM_tab$TE
col_fun <- colorRamp2(
  breaks = c(-4, 15),
  colors = c("white",  "red")
)

TE_categories <- TE_list_tab$Class[match(rownames(TPM_mat), TE_list_tab$TE)]

bottom_anno <- HeatmapAnnotation(
  empty = anno_empty(height = unit(0.1, "mm"), border = FALSE)
)
top_anno <- HeatmapAnnotation(
  
  
  

  labels = anno_text(
    col_labels,
    rot = 45,
    just = c(0, 1), # (Using the tweak from earlier to shift left)
    gp = gpar(fontsize = 12),
    location = unit(0.1, "npc") - unit(2, "mm")
  ),
  
  
  dist_boxplot = anno_boxplot(
    TPM_mat, 
    gp = gpar(fill = "#CCCCCC"),
    annotation_height = unit(4, "cm"),
    ylim = c(-5, 15),
    outline = F
  ),
  Group = anno_block(
    gp = gpar(fill = c("skyblue", "pink2"), col = "white"), # Background and border colors
    labels = c("nos-Gal4", "piwi KD"),                                 # Text inside the bars
    labels_gp = gpar(col = "black", fontsize = 10, fontface = "bold") # Text styling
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
  TPM_mat,
  col = col_fun,
  cluster_columns = FALSE,
  cluster_rows = TRUE,
  show_column_names = F,
  column_split = genotype_groups, 
  column_gap = unit(0, "mm"),
  top_annotation = top_anno,
  row_names_gp = gpar(fontsize = 7),# custom labels
  bottom_annotation = bottom_anno,
  column_title = NULL,
  
  left_annotation = row_anno_heat,
  heatmap_legend_param = list(
    at = c(-4,5, 15),
    labels = c("-4", "5", "15"),
    color_bar = "continuous",
    direction = "horizontal",
    legend_width = unit(6, "cm"),
    title = "TE Expression (log2 TPM)",
    title_gp = gpar(fontsize = 12, fontface = "bold")
  )
)

pdf(file.path(out_dir, out_file), width = 6, height = 15)
draw(hmap, heatmap_legend_side = "bottom",
     annotation_legend_side = "bottom",
     padding = unit(c(0, 0, 0, 6), "mm"))
dev.off()




