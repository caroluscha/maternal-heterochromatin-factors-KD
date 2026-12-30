# Figure S18: developmental changes in TE RNA between successive stages in driver controls (volcano plots)
# Input:  ../../reference/tables/nos_<stage1>_vs_<stage2>_diff_express_all_star.txt (RNA-seq 07b)
#         ../../reference/annotations/dmel_TE_list_table.txt
# Output: ../plots/FigureS18_TE_nos_stages_diff_express_volcano.pdf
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
TE_list_file <- "dmel_TE_list_table.txt"

### Open files ###
TE_list_tab <- fread(file.path(anno_dir, TE_list_file))

### Define variables ###
stages_all1 <- c("emb_st2_3","emb_st4E", "emb_st4L", "emb_st5E")
stages_all2 <- c("emb_st4E","emb_st4L", "emb_st5E", "emb_st5L")
stages_labels <- c("nos-Gal4 Stage 2/3 to 4E", "nos-Gal4 Stage 4E to 4L", "nos-Gal4 Stage 4L to 5E", "nos-Gal4 Stage 5E to 5L")
target_TEs <- c("Rt1b", "opus", "R1A1-element", "roo", "F-element", "Doc", "HMS-Beagle", "3S18")
genotype <- "nos"

TE_list <- TE_list_tab$TE
plot_list <- list()
pval_max <- 30

for (i in seq_along(stages_all1)) {
  stge1 <- stages_all1[i]
  stge2 <- stages_all2[i]
  stage_label <- stages_labels[i]
  compare_stages <- paste0(stge1,"_vs_", stge2)
  
  ###
  
  diff_express_file <- grep(x = diff_express_files, pattern = compare_stages, value = T) %>% 
    grep(pattern = genotype, value = T)
  diff_express_tab <- fread(file.path(tables_dir, diff_express_file))
  
  TE_diff_express_tab <- diff_express_tab[Geneid %in% TE_list]
    
  
  
  
  TE_diff_express_tab[,padj_capped := pmin(-log10(padj), pval_max)]
  TE_diff_express_tab[,log2FoldChange_capped := pmax(pmin(log2FoldChange, 15), -10)]
  
  
  TE_diff_express_tab[, bias_group := "Not Significant"]
  TE_diff_express_tab[padj <= 0.05 & log2FoldChange >= 1, bias_group := "Later Stage"]
  TE_diff_express_tab[padj <= 0.05 & log2FoldChange <= -1, bias_group := "Earlier Stage"]
  
  TE_diff_express_tab[, bias_group := factor(bias_group, 
                                             levels = c("Not Significant", 
                                                        "Later Stage", 
                                                        "Earlier Stage"))]
  
  
  
  TE_diff_express_tab <- TE_diff_express_tab[order(bias_group)]
  
  
  
  
  target_TE_tab <- TE_diff_express_tab[Geneid %in% target_TEs]
  
  diff <- ggplot(TE_diff_express_tab, aes(x = log2FoldChange_capped, y = padj_capped, colour = bias_group)) +
    geom_point( size = 2) +
    geom_point(data = target_TE_tab, size = 2, colour = "cyan") +
    scale_colour_manual(
      values = c("Not Significant" = "grey20",
                 "Earlier Stage" = "orange2",
                 "Later Stage" = "steelblue2"),
      breaks = c("Earlier Stage", "Later Stage"), # Hides 'Not Significant' from the legend
      drop = F, # Forces empty factor levels to stay in the legend
      name = NULL
    ) +
    
    geom_text_repel(data = TE_diff_express_tab, aes(label = Geneid), max.overlaps = 5,  show.legend = FALSE, colour = "black") +
    geom_text_repel(data = target_TE_tab, aes(label = Geneid), max.overlaps = Inf, 
                    colour = "black", fontface = "bold", show.legend = FALSE,
                    min.segment.length = 0, box.padding = 0.5) +
    
    geom_vline(xintercept = c(-1,1), linetype = "longdash") +
    geom_hline(yintercept = -log10(0.05), linetype = "longdash") +
    ggtitle(stage_label) +
    coord_cartesian(xlim = c(-10, 15), ylim = c(0, pval_max))+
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
  x = c(1, 2, 3), 
  y = c(1, 2, 3), 
  bias_group = factor(c("Later Stage", "Earlier Stage",  "piwi KD st H3K9me3+ TEs"), 
                      levels = c("Later Stage", "Earlier Stage",  "piwi KD st H3K9me3+ TEs"))
)

# Build an empty plot that only serves to generate a perfect legend
manual_legend <- ggplot(dummy_legend_data, aes(x = x, y = y, colour = bias_group)) +
  geom_point(alpha = 0) + 
  scale_colour_manual(
    values = c("Later Stage" = "steelblue3", "Earlier Stage" = "orange2" , "piwi KD st H3K9me3+ TEs" = "cyan"),
    name = NULL
  ) +  
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 5))) +
  theme_void()+# Makes axes, grids, and background completely invisible
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.text = element_text(size = 14), # r=20 adds spacing between the two keys
    legend.key.size = unit(0.6, "cm"))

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


ggsave(paste0(out_dir, "FigureS18_TE_", genotype, "_stages_diff_express_volcano.pdf"),
       plot = final_plot,
       device = "pdf",
       width = 10, height = 10, units = "in"
)
