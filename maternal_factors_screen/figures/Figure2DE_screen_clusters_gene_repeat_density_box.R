# Organized from: raw/scripts/make_plots/RNAipaper_Figure2DE_RNAI_screen_genome_wide_clusters_repeat_content_box.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)


### Define Variables ###
TE_fams <- c("Helitron", "P-element", "Transib",
             "Bel-Pao", "I-element", "PiggyBac", 
             "CR1", "Jockey", "R1",
             "Copia", "Loa", "R2", "hAT",
             "Gypsy", "MuDR", "Tc1-Mariner", 
             "exons", "all_rep", "satel")
TE_fam_labels <- c("Helitron", "P-element", "Transib",
                   "Bel-Pao", "I-element", "PiggyBac", 
                   "CR1", "Jockey", "R1",
                   "Copia", "Loa", "R2", "hAT",
                   "Gypsy", "MuDR", "Tc1-Mariner", 
                   "Genes", "Repeat", "Satellite")
### Directories ### 
anno_dir <- "../../reference/annotations/feat_density/"
out_dir <- "../plots/"

### Files ### 
cluster_file <- "mel.chip.anova.cluster.bed"
TE_dens_fam_files <- list.files(anno_dir, "_10kb_featdens.sorted.bed")
repeat_dens_file <- grep("_all_rep_", TE_dens_fam_files, value = T)
gene_dens_file <- grep("_exons_", TE_dens_fam_files, value = T)



### Open Files ###
cluster_bed <- fread(file.path("../../reference/tables/", cluster_file))   # written by Figure2BC

repeat_dens_bed <- fread(file.path(anno_dir, repeat_dens_file), select = c(1,2,7))

plot_table <- merge(cluster_bed, repeat_dens_bed, by = c("V1", "V2"))[
  ,box_color := case_when(
    V4 == 1 ~ "#E41A1C",
    V4 == 2 ~ "#377EB8",
    V4 == 3 ~ "#4DAF4A",
    V4 == 4 ~ "#984EA3",
    T ~ "black"
  )]
setnames(plot_table, c("V1", "V2", "V3", "V4", "V7"), c("chr", "start", "end", "cluster", "repeat_dens"))
plot_table[, cluster_label := paste0(ifelse(cluster == 0,
                                            paste0("Not Sig."),
                                            paste0("Cluster ", cluster)), "\n(n=", .N, ")"), by = cluster]



### Repeat Density Plot ###
p <- ggplot(plot_table, aes(x = cluster_label, y = repeat_dens, fill = box_color)) +
  geom_boxplot() +
  scale_fill_identity()+
  xlab(NULL) + ylab("Repeat Density") +
  theme_classic()+
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    legend.text = element_text(size = 14), 
    legend.key.size = unit(0.6, "cm"),
    legend.position = c(0.95, 0.95),
    legend.justification = c(1, 1),
    legend.title = element_blank()
  ) 
p

ggsave(file.path(out_dir, "Figure2E_RNAi_screen_geno_window_cluster_repeat_dens_box.pdf"),
       plot = p,
       device = "pdf",
       width = 6, height = 5, units = "in"
)


### Gene Density Plot ###
gene_dens_bed <- fread(file.path(anno_dir, gene_dens_file), select = c(1,2,7))

gene_plot_table <- merge(cluster_bed, gene_dens_bed, by = c("V1", "V2"))[
  ,box_color := case_when(
    V4 == 1 ~ "#E41A1C",
    V4 == 2 ~ "#377EB8",
    V4 == 3 ~ "#4DAF4A",
    V4 == 4 ~ "#984EA3",
    T ~ "black"
  )]
setnames(gene_plot_table, c("V1", "V2", "V3", "V4", "V7"), c("chr", "start", "end", "cluster", "gene_dens"))
gene_plot_table[, cluster_label := paste0(ifelse(cluster == 0,
                                                 paste0("Not Sig."),
                                                 paste0("Cluster ", cluster)), "\n(n=", .N, ")"), by = cluster]

p_gene <- ggplot(gene_plot_table, aes(x = cluster_label, y = gene_dens, fill = box_color)) +
  geom_boxplot() +
  scale_fill_identity()+
  xlab(NULL) + ylab("Gene Density") +
  theme_classic()+
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    legend.text = element_text(size = 14), 
    legend.key.size = unit(0.6, "cm"),
    legend.position = c(0.95, 0.95),
    legend.justification = c(1, 1),
    legend.title = element_blank()
  ) 
p_gene

ggsave(file.path(out_dir, "Figure2D_RNAi_screen_geno_window_cluster_gene_dens_box.pdf"),
       plot = p_gene,
       device = "pdf",
       width = 6, height = 5, units = "in"
)


### Per-Family Density Plots ###
plot_list <- list()
i <- 1
for (i in seq_along(TE_fams)) {
  TE_fam <- TE_fams[i]
  TE_fam_label <- TE_fam_labels[i]
  TE_dens_fam_file <- grep(paste0("_",TE_fam, "_"),TE_dens_fam_files, value = T)
  
  TE_fam_dens_bed <- fread(file.path(anno_dir, TE_dens_fam_file), select = c(1,2,7))
  
  TE_fam_plot_table <- merge(cluster_bed, TE_fam_dens_bed, by = c("V1", "V2"))[
    ,box_color := case_when(
      V4 == 1 ~ "#E41A1C",
      V4 == 2 ~ "#377EB8",
      V4 == 3 ~ "#4DAF4A",
      V4 == 4 ~ "#984EA3",
      T ~ "black"
    )]
  setnames(TE_fam_plot_table, c("V1", "V2", "V3", "V4", "V7"), c("chr", "start", "end", "cluster", "repeat_dens"))
  TE_fam_plot_table[, cluster_label := paste0(ifelse(cluster == 0,
                                                     paste0("Not Sig."),
                                                     paste0("Cluster ", cluster)), "\n(n=", .N, ")"), by = cluster]
  
  pfam <- ggplot(TE_fam_plot_table, aes(x = cluster_label, y = repeat_dens, fill = box_color)) +
    geom_boxplot() +
    scale_fill_identity()+
    xlab(NULL) + ylab(paste0(TE_fam_label ," Density")) +
    ggtitle(TE_fam_label) +
    theme_classic() +
    theme(
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_text(color = "black"),
      axis.title = element_text(size = 18),
      axis.text = element_text(size = 15),
      legend.text = element_text(size = 14), 
      legend.key.size = unit(0.6, "cm"),
      legend.position = "right",
      legend.justification = c(1, 1),
      legend.title = element_blank()
    ) 
  plot_list[[i]] <- pfam
}

final_plot <- wrap_plots(plot_list, ncol = 2) 

TE_fam_plot_height <- length(TE_fams)/2 *5
# not a dissertation figure, so no figure label
ggsave(file.path(out_dir, "RNAi_screen_geno_window_cluster_by_TE_fam_dens_box.pdf"),
       plot = final_plot,
       device = "pdf",
       width = 12, height = TE_fam_plot_height, units = "in"
)