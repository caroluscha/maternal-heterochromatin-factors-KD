# Figure S15: size distribution of small RNAs in ovaries and unfertilized eggs, by feature
# Input:  ../small-rna-seq/processed/read_length_distribution/<lib>_..._read_len_hist.txt (small RNA 07)
#         ../../reference/metadata/piwi_metadata_small_RNA.tsv
# Output: ../plots/FigureS15_sRNA_size_distribution_frac_reads_all_features_18_32bp.pdf
library(dplyr)
library(data.table)
library(ggplot2)
library(patchwork)
library(grid)
library(cowplot)


### Directories ###
len_hist_dir <- "../small-rna-seq/processed/read_length_distribution/"
metadata_dir <- "../../reference/metadata/"
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = F)
### File names ###
len_hist_files <- list.files(path = len_hist_dir, pattern = "_read_len_hist.txt")
metadata_file <- "piwi_metadata_small_RNA.tsv"

### Open files and setup variables ###
metadata_tab <- fread(file.path(metadata_dir, metadata_file))

geno_groups <- c("nos_ova", "piwi_ova", "nos_emb_unfer", "piwi_emb_unfer")
geno_groups_labels <- c("nos-Gal4 Ovaries", "piwi KD Ovaries",  "nos-Gal4 Embryos", "piwi KD Embryos")

features_all <- c("miRNA", "Gene", "TE", "Satellite",   "Intergenic")
fill_colors <- c(
  "miRNA" = "#F6EB14",
  
  "Gene" = "firebrick",
  
  "TE" = "darkgreen",
  "Satellite" = "#59C7EB",
  "Intergenic" = "gray"
  
)

legend_df <- data.frame(
  category = names(fill_colors),
  x = 1, y = 1:length(fill_colors)
)

legend_plot <- ggplot(legend_df, aes(x = x, y = y, fill = category)) +
  geom_tile() +
  scale_fill_manual(values = fill_colors, name = "Features") +
  theme_void(base_size = 14) +  # adjust font size to match your plots
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 19),
    legend.key.height = unit(1.5, "lines"),
    legend.key.size = unit(1.5, "lines"),                   # Box size
    legend.key.width = unit(1.5, "lines") 
  )
legend_only <- get_legend(legend_plot)

plot_list_frac <- list()
for (j in seq_along(geno_groups)){
  geno <- geno_groups[j]
  geno_group_label <- geno_groups_labels[j]
  geno_meta <- metadata_tab[Group == geno]
  hist_list <- vector("list", length(geno_meta$Library))
  for (i in seq_along(geno_meta$Library)){
  
    lib <- geno_meta$Library[i]
  
    miRNA_file <-          grep(pattern = paste0(lib,"_"), x = len_hist_files, value = T) %>% grep(pattern = "dmel_mature_DNA", value = T)
    coding_gene_file <-    grep(pattern = paste0(lib,"_"), x = len_hist_files, value = T) %>% grep(pattern = "61.coding_gene_assigned_read_len_hist.txt", value = T)
    TE_file <-             grep(pattern = paste0(lib,"_"), x = len_hist_files, value = T) %>% grep(pattern = "TE_assigned_read_len_hist.txt", value = T) 
    satel_file <-      grep(pattern = paste0(lib,"_"), x = len_hist_files, value = T) %>% grep(pattern = "satel_assigned_read_len_hist.txt", value = T) 
    unassigned_file <-     grep(pattern = paste0(lib,"_"), x = len_hist_files, value = T) %>% grep(pattern = "unassigned_read_len_hist.txt", value = T)
  
    miRNA_hist <-           fread(paste0(len_hist_dir, miRNA_file))           %>% mutate(feature = "miRNA")
    coding_gene_hist <-     fread(paste0(len_hist_dir, coding_gene_file))     %>% mutate(feature = "Gene")
    TE_hist <-              fread(paste0(len_hist_dir, TE_file))              %>% mutate(feature = "TE")
    satel_hist <-           fread(paste0(len_hist_dir, satel_file))           %>% mutate(feature = "Satellite")
    unassigned_hist <-      fread(paste0(len_hist_dir, unassigned_file))      %>% mutate(feature = "Intergenic")
  
    all_features_hist <- rbind(miRNA_hist,     
                             coding_gene_hist,
                             
                             TE_hist,         
                             satel_hist,  
                             unassigned_hist) 
  colnames(all_features_hist) <- c("bp", "counts", "feature")
  
  all_features_hist <- all_features_hist %>% mutate(frac_reads = counts/sum(counts)) %>% 
    filter(bp < 33)
  hist_list[[i]] <- all_features_hist
  }
  combined_hist <- rbindlist(hist_list)
  reads_size_tab_all <- combined_hist[, .(mean_frac_reads = mean(frac_reads)), by = .(bp, feature)]
  
  read_size_frac <- ggplot(data = reads_size_tab_all, 
                           aes(x = bp, y = mean_frac_reads,
                               fill = factor(feature, features_all))) +
    geom_col(position = "stack") +
    labs(fill = "Features", y = "Fraction of Total Reads", x = "Length (bp)") +
    coord_cartesian(ylim = c(0, 0.3)) +
    scale_fill_manual(
      values = fill_colors 
    ) +
    ggtitle(geno_group_label) +
    scale_x_continuous(breaks = seq(18, 32, by = 1)) +
    theme_classic() + 
    theme(axis.text = element_text(size = 12),
          axis.title = element_text(size = 19),
          plot.title = element_text(size = 20, face = "italic"),
          legend.position = "none")
  plot_list_frac[[j]] <- read_size_frac
  
}
plot_grid_frac <- wrap_plots(
  plot_list_frac,
  ncol = 4                     # 5 plots per row (no label column)
)

final_plot_frac <- cowplot::plot_grid(
  plot_grid_frac,
  legend_only,
  nrow = 2,
  rel_heights = c(1, 0.12)     # Adjust legend width as needed
)

out_name_frac_all <- "FigureS15_sRNA_size_distribution_frac_reads_all_features_18_32bp.pdf"

ggsave(paste0(out_dir, out_name_frac_all),
       plot = final_plot_frac,
       width = 20, height = 5.5, units = "in", device = "pdf"
)

