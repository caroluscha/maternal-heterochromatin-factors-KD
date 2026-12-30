# Organized from: raw/scripts/make_plots/piwipaper_FigureS_diff_gene_express_volcano.R
# STATUS: reviewed (Dec 30, 2026)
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

### Open files ###

coding_gene_list_tab <- fread(file.path(anno_dir, "feature_beds/", coding_gene_list_file))

### Define variables ###
stages_all <- c("ova", "emb_st2_3","emb_st4E", "emb_st4L")
stages_labels <- c("Ovaries", "Embryo Stage2/3", "Embryo Stage4E", "Embryo Stage4L")
target_genes <- c("piwi")
coding_gene_list <- sub(x = coding_gene_list_tab$V10, pattern = ".*Name=", replacement = "") %>% sub(pattern = ";.*", replacement = "")
plot_list <- list()

for (i in seq_along(stages_all)) {
  stge <- stages_all[i]
  stage_label <- stages_labels[i]
  
  diff_express_file <- paste0("nos_piwi_", stge, "_diff_express_all_star.txt")
  diff_express_tab <- fread(paste0(tables_dir, diff_express_file))
  
  gene_diff_express_tab <- diff_express_tab[Geneid %in% coding_gene_list]
  
  
  gene_diff_express_tab[,padj_capped := pmin(-log10(padj), 100)]
  gene_diff_express_tab[,log2FoldChange_capped := pmax(pmin(log2FoldChange, 15), -10)]
  
  # 1. CREATE A SINGLE FACTOR COLUMN FOR CLASSIFICATION
  gene_diff_express_tab[, bias_group := "Not Significant"]
  gene_diff_express_tab[padj <= 0.05 & log2FoldChange >= 1, bias_group := "piwi KD bias Genes"]
  gene_diff_express_tab[padj <= 0.05 & log2FoldChange <= -1, bias_group := "nos-Gal4 bias Genes"]
  
  # 2. FORCE IT AS A FACTOR (This prevents ggplot from dropping empty categories)
  gene_diff_express_tab[, bias_group := factor(bias_group, 
                                             levels = c("Not Significant", 
                                                        "piwi KD bias Genes", 
                                                        "nos-Gal4 bias Genes"))]
  
  # 3. SORT DATA SO COLORED POINTS DRAW ON TOP OF GREY ONES
  gene_diff_express_tab <- gene_diff_express_tab[order(bias_group)]
  
  # Subset data just for the text labels
  piwi_gene <- gene_diff_express_tab[bias_group == "piwi KD bias Genes"][!Geneid %in% target_genes]
  nos_gene <- gene_diff_express_tab[bias_group == "nos-Gal4 bias Genes"][!Geneid %in% target_genes]
  
  target_gene_tab <- gene_diff_express_tab[Geneid %in% target_genes]
  other_gene_tab <- gene_diff_express_tab[!Geneid %in% target_genes]
  
  # 4. PLOT WITH A SINGLE GEOM_POINT
  diff <- ggplot(gene_diff_express_tab, aes(x = log2FoldChange_capped, y = padj_capped, colour = bias_group)) +
    
    geom_point( size = 2) +
    geom_point(data = target_gene_tab, size = 2, colour = "cyan") +
    scale_colour_manual(
      values = c("Not Significant" = "grey",
                 "piwi KD bias Genes" = "red",
                 "nos-Gal4 bias Genes" = "blue"),
      breaks = c("piwi KD bias Genes", "nos-Gal4 bias Genes"), # Hides 'Not Significant' from the legend
      drop = F, # Forces empty factor levels to stay in the legend
      name = NULL
    ) +
    
    geom_text_repel(data = piwi_gene, aes(label = Geneid), max.overlaps = 10,  show.legend = FALSE, colour = "black") +
    geom_text_repel(data = nos_gene, aes(label = Geneid), max.overlaps = 10,  show.legend = FALSE, colour = "black") +
    geom_text_repel(data = target_gene_tab, aes(label = Geneid), max.overlaps = Inf, colour = "black", fontface = "bold", 
                    show.legend = FALSE) +
    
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

dummy_legend_data <- data.frame(
  x = c(1, 2, 3), 
  y = c(1, 2, 3), 
  bias_group = factor(c("piwi KD bias Genes", "nos-Gal4 bias Genes", "piwi"), 
                      levels = c("piwi KD bias Genes", "nos-Gal4 bias Genes", "piwi"))
)

# Build an empty plot that only serves to generate a perfect legend
manual_legend <- ggplot(dummy_legend_data, aes(x = x, y = y, colour = bias_group)) +
  geom_point(alpha = 0) + 
  scale_colour_manual(
    values = c("piwi KD bias Genes" = "red", "nos-Gal4 bias Genes" = "blue", "piwi" = "cyan"),
    name = NULL
  ) +  
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 5))) +
  theme_void()+# Makes axes, grids, and background completely invisible
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 14), # r=20 adds spacing between the two keys
    legend.key.size = unit(0.6, "cm"))

###################
layout_design <- "
ABCD
LLLL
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
    heights = c(1, 0.001) 
  )


ggsave(paste0(out_dir, "FigureS1_diff_gene_express_volcano.pdf"),
       plot = final_plot,
       device = "pdf",
       width = 20, height = 5, units = "in"
)


