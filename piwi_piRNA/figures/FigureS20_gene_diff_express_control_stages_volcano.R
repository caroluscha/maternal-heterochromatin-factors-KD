# Figure S20: developmental changes in host-gene expression between successive stages in driver controls (volcano plots)
# Input:  ../../reference/tables/nos_<stage1>_vs_<stage2>_diff_express_all_star.txt (RNA-seq 07b)
#         ../../reference/annotations/feature_beds/dmel-all-r6.61_coding_genes_only.bed
#         ../../reference/tables/ ZGA minor (st4 early, late), ZGA major (st5) and maternal-decay gene lists (outside inputs)
# Output: ../plots/FigureS20_gene_nos_stages_diff_express_volcano.pdf
library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggrepel)


### Directories ###
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
diff_express_files <- list.files(path = tables_dir, pattern = "_diff_express_all_star.txt") %>% 
  grep(pattern = "sRNA", invert = T, value = T)
coding_gene_list_file <- "dmel-all-r6.61_coding_genes_only.bed"
early_st4_up_genes_list_file <- "st4_ZGA_minor_upregulated_early_genes.txt"
late_st4_up_genes_list_file <- "st4_ZGA_minor_upregulated_late_genes.txt"
st5_up_genes_list_file <- "st5_ZGA_major_upregulated_genes.txt"
maternal_decay_gene_list_file <- "maternal_decay_only_gene_list.txt"

### Open files ###
coding_gene_list_tab <- fread(file.path(anno_dir,"feature_beds", coding_gene_list_file))
early_st4_up_genes_list <- fread(file.path(tables_dir, early_st4_up_genes_list_file))[[1]]
late_st4_up_genes_list <- fread(file.path(tables_dir, late_st4_up_genes_list_file))[[1]]
st5_up_genes_list <- fread(file.path(tables_dir, st5_up_genes_list_file))[[1]]
maternal_decay_gene_list <- fread(file.path(tables_dir, maternal_decay_gene_list_file))[[1]]

### Define variables ###
stages_all1 <- c("emb_st2_3","emb_st4E", "emb_st4L", "emb_st5E")
stages_all2 <- c("emb_st4E","emb_st4L", "emb_st5E", "emb_st5L")
stages_labels <- c("nos-Gal4 Stage 2/3 to 4E", "nos-Gal4 Stage 4E to 4L", "nos-Gal4 Stage 4L to 5E", "nos-Gal4 Stage 5E to 5L")
target_genes <- c("piwi")
genotype <- "nos"

coding_gene_list <- sub(x = coding_gene_list_tab$V10, pattern = ".*Name=", replacement = "") %>% sub(pattern = ";.*", replacement = "")
plot_list <- list()

for (i in seq_along(stages_all1)) {
  stge1 <- stages_all1[i]
  stge2 <- stages_all2[i]
  stage_label <- stages_labels[i]
  compare_stages <- paste0(stge1,"_vs_", stge2)
  
  ###
  
  diff_express_file <- grep(x = diff_express_files, pattern = compare_stages, value = T) %>% 
    grep(pattern = genotype, value = T)
  diff_express_tab <- fread(file.path(tables_dir, diff_express_file))
  
  gene_diff_express_tab <- diff_express_tab[Geneid %in% coding_gene_list]
  
  gene_diff_express_tab[,padj_capped := pmin(-log10(padj), 100)]
  gene_diff_express_tab[,log2FoldChange_capped := pmax(pmin(log2FoldChange, 15), -10)]
  
  gene_diff_express_tab[, bias_group := "Not Significant"]
  gene_diff_express_tab[padj <= 0.05 & log2FoldChange >= 1, bias_group := "Later Stage"]
  gene_diff_express_tab[padj <= 0.05 & log2FoldChange <= -1, bias_group := "Earlier Stage"]
  
  gene_diff_express_tab[, bias_group := factor(bias_group, 
                                             levels = c("Not Significant", 
                                                        "Later Stage", 
                                                        "Earlier Stage"))]
  
  
  gene_diff_express_tab <- gene_diff_express_tab[order(bias_group)]
  
  
  # Subset data just for the text labels
  stage2_gene <- gene_diff_express_tab[bias_group == "Later Stage"]
  stage1_gene <- gene_diff_express_tab[bias_group == "Earlier Stage"]
  
  
  target_gene_tab <- gene_diff_express_tab[Geneid %in% target_genes]
  early_st4_upreg_gene_tab <- gene_diff_express_tab[Geneid %in% early_st4_up_genes_list]
  late_st4_upreg_gene_tab <- gene_diff_express_tab[Geneid %in% late_st4_up_genes_list]
  st5_upregulated_gene_tab <- gene_diff_express_tab[Geneid %in% st5_up_genes_list]
  maternal_decay_gene_tab <- gene_diff_express_tab[Geneid %in% maternal_decay_gene_list]
  
  diff <- ggplot(gene_diff_express_tab, aes(x = log2FoldChange_capped, y = padj_capped, colour = bias_group)) +
    geom_point( size = 2) +
    geom_point(data = target_gene_tab, size = 2, colour = "cyan") +
    geom_point(shape = 1, data = early_st4_upreg_gene_tab, size = 2, colour = "blue") +
    geom_point(shape = 1, data = late_st4_upreg_gene_tab, size = 2, colour = "blue") +
    geom_point(shape = 1, data = st5_upregulated_gene_tab, size = 2, colour = "red") +
    geom_point(shape = 1, data = maternal_decay_gene_tab, size = 2, colour = "yellow") +
    scale_colour_manual(
      values = c("Not Significant" = "grey20",
                 "Earlier Stage" = "orange2",
                 "Later Stage" = "steelblue2"),
      breaks = c("Earlier Stage", "Later Stage"), # Hides 'Not Significant' from the legend
      drop = F, # Forces empty factor levels to stay in the legend
      name = NULL
    ) +
    
    geom_text_repel(data = stage2_gene, aes(label = Geneid), max.overlaps = 10,  show.legend = FALSE, colour = "black") +
    geom_text_repel(data = stage1_gene, aes(label = Geneid), max.overlaps = 10,  show.legend = FALSE, colour = "black") +
    geom_text_repel(data = target_gene_tab, aes(label = Geneid), max.overlaps = Inf ,colour = "black", fontface = "bold", show.legend = FALSE) +
    
    geom_vline(xintercept = c(-1,1), linetype = "longdash") +
    geom_hline(yintercept = -log10(0.05), linetype = "longdash") +
    ggtitle(stage_label) +
    coord_cartesian(xlim = c(-10, 15), ylim = c(0, 100))+
    ylab("-log10(p-value)") + xlab("log2 Fold Change") +
    guides(colour = guide_legend(override.aes = list(size = 5))) +
    theme_classic() +
    theme(axis.title = element_text(size = 18),
          plot.title = element_text(size = 18, face = "italic"),
          axis.text = element_text(size = 15),
          legend.position = "none",
          legend.key.size = unit(0.8, "cm"),        
          legend.text = element_text(size = 18, margin = margin(t = 4))
    )
  
  plot_list[[i]] <- diff
  
}
##############################
dummy_legend_data <- data.frame(
  x = 1:6, 
  y = 1:6, 
  bias_group = factor(
    c("Earlier Stage", "Later Stage", "piwi", "ZGA minor", "ZGA major", "Maternal Decay"), 
    levels = c("Earlier Stage", "Later Stage", "piwi", "ZGA minor", "ZGA major", "Maternal Decay")
  )
)

# 2. Build the manual legend plot mapping BOTH colour and shape
manual_legend <- ggplot(dummy_legend_data, aes(x = x, y = y, colour = bias_group, shape = bias_group)) +
  geom_point(alpha = 0) + # Invisible points on the plot itself
  
  # Set the colors matching your main plot
  scale_colour_manual(
    name = NULL,
    values = c(
      "Earlier Stage" = "orange2",
      "Later Stage" = "steelblue2", # Matched to your main plot's 'steelblue2'
      "piwi" = "cyan",
      "ZGA minor" = "blue",
      "ZGA major" = "red",
      "Maternal Decay" = "yellow"
    )
  ) +
  
  # Set the shapes matching your main plot
  scale_shape_manual(
    name = NULL,
    values = c(
      "Earlier Stage" = 16, # Solid dot (ggplot default)
      "Later Stage" = 16,   # Solid dot
      "piwi" = 16,          # Solid dot
      "ZGA minor" = 1, # Hollow circle (from shape=1 in your code)
      "ZGA major" = 1,    # Hollow circle (from shape=1 in your code)
      "Maternal Decay" = 1    
    )
  ) +  
  
  # Override aesthetics so the invisible points show up in the legend
  guides(
    colour = guide_legend(override.aes = list(alpha = 1, size = 5, stroke = 1.5)),
    shape = guide_legend(override.aes = list(alpha = 1, size = 5, stroke = 1.5))
  ) +
  
  # Clean theme
  theme_void() + 
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.text = element_text(size = 14), 
    legend.key.size = unit(0.6, "cm")
  )

###################

layout_design <- "
AB
CD
LL
"
final_plot <- wrap_plots(
  A = plot_list[[1]], 
  B = plot_list[[2]], 
  C = plot_list[[3]], 
  D = plot_list[[4]], 
  L = manual_legend
) + 
   plot_layout(
    design = layout_design, 
    heights = c(1, 1, 0.001) # Adjust height of the legend row as needed
   )


ggsave(paste0(out_dir, "FigureS20_gene_", genotype, "_stages_diff_express_volcano.pdf"),
       plot = final_plot,
       device = "pdf",
       width = 10, height = 10, units = "in"
)
