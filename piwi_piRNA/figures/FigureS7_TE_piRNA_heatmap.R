# Figure S7: TE-mapping piRNAs in ovaries and unfertilized eggs (heatmap)
# Input:  ../../reference/tables/pirna_CPM_TEcon_table_avg.txt (small RNA 11a)
#         ../../reference/annotations/dmel_TE_list_table.txt (TE class side bar)
# Output: ../plots/FigureS7_TE_piRNA_CPM_TEcon_heat.pdf
library(data.table)
library(ComplexHeatmap)
library(circlize)
library(grid)

### Directories ###
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"
out_dir <- "../plots/"

### Files ###
CPM_file <- "pirna_CPM_TEcon_table_avg.txt"
TE_list_file <- "dmel_TE_list_table.txt"
out_file <- "FigureS7_TE_piRNA_CPM_TEcon_heat.pdf"


### Open Files ###
CPM_tab <- fread(file.path(tables_dir, CPM_file))
TE_list_tab <- fread(file.path(anno_dir ,TE_list_file))

### Define Variables ###

group_colors <- c("LTR" = "darkgreen", 
                  "DNA" = "steelblue",
                  "LINE" = "orange3",
                  "RC" = "lightblue")

col_labels <- c("nos-Gal4 Ovaries", "piwi KD Ovaries", 
                "nos-Gal4 Embryos", "piwi KD Embryos"
)
CPM_mat <- as.matrix(CPM_tab[,-1])
rownames(CPM_mat) <- CPM_tab$TE
col_fun <- colorRamp2(
  breaks = c(0, 15),
  colors = c("white", "red")
)

TE_categories <- TE_list_tab$Class[match(rownames(CPM_mat), TE_list_tab$TE)]

bottom_anno <- HeatmapAnnotation(
  empty = anno_empty(height = unit(0.1, "mm"), border = FALSE)
)

top_anno <- HeatmapAnnotation(
  labels = anno_text(
    col_labels,
    rot = 30,
    just = c("left", "top"),
    gp = gpar(fontsize = 12),
    location = unit(0.1, "npc") - unit(1, "mm")
  ),
  dist_boxplot = anno_boxplot(
    CPM_mat, 
    gp = gpar(fill = "#CCCCCC"),
    annotation_height = unit(4, "cm"),
    ylim = c(0, 20),
    outline = F
  ),
  annotation_name_side = "left",        # optional: hides 'labels' title
  annotation_name_gp = gpar(fontsize = 0), # effectively hides it
  height = unit(6, "cm")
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
  CPM_mat,
  col = col_fun,
  cluster_columns = FALSE,
  cluster_rows = TRUE,
  show_column_names = F,  # turn off default labels
  top_annotation = top_anno,
  row_names_gp = gpar(fontsize = 7),# custom labels
  bottom_annotation = bottom_anno,
  
  #column_names_rot = 45,
  left_annotation = row_anno_heat,
  heatmap_legend_param = list(
    at = c(0, 10, 15),
    labels = c("0", "10", "15"),
    color_bar = "continuous",
    direction = "horizontal",
    legend_width = unit(6, "cm"),
    title = "piRNA log2 Normalized Counts",
    title_gp = gpar(fontsize = 12, fontface = "bold")
  )
)

pdf(file.path(out_dir, out_file), width = 6, height = 15)
draw(hmap, heatmap_legend_side = "bottom",
     annotation_legend_side = "bottom",
     padding = unit(c(1, 1, 1, 6), "mm"))
dev.off()




