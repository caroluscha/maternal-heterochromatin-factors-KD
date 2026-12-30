# Organized from: raw/scripts/make_plots/piwipaper_Figure1A_nos_piwi_nodriver_piwikd_st4_enrich_genome_wide.R
# STATUS: reviewed (Dec 30, 2026)
library(dplyr)
library(ggplot2)
library(data.table)
library(cowplot)
library(patchwork)

### Directories ###
enrich_dir <- "../chip-seq/processed/enrich/20kb/"
out_plots_dir <- "../plots/"
features_anno_dir <- "../../reference/annotations/feat_density/"


### File names ###
enrich_files <- list.files(path = enrich_dir, pattern = "_20kb_avg.enrich4") %>%
  grep(pattern = "wholechr", invert = T, value = T)
features_anno_files <- list.files(path = features_anno_dir, "_20kb_featdens.sorted.bed")

### Open files ###


chromosomes_labels <- factor(c("X", "2L", "2R", "3L", "3R", "4", "Y"),
                             levels = c("X", "2L", "2R", "3L", "3R", "4", "Y"))

feat_groups=c(
  "Bel-Pao",
  "Jockey",
  "Copia",
  "Gypsy", 
  "all_rep",
  "exons"
)
feat_groups_labels=c(
 "Bel-Pao",
  "Jockey",
  "Copia",
  "Gypsy",
  "All Repeats",
  "Genes"
  
  
  
)
track_colors <- c(
  "Bel-Pao" = "purple",
  "Jockey" = "steelblue",
  "Copia"       = "cyan4",
  "Gypsy"           = "darkgreen",
  "all_rep" = "gray30",
  "exons" = "gray10"
  
)

geno_groups <- c(
  "nos_emb_st4_H3K9me3", 
  "piwi_no_driver_emb_st4_H3K9me3",
  "CanS_emb_st4_H3K9me3",
  "piwi_emb_st4_H3K9me3"
)
geno_groups_labels <- c(
  "nos-Gal4 Stage 4",
  "UAS-piwi Stage 4",
  "CanS Stage 4",
  "piwi KD Stage 4"
  )


all_plots <- list()
feat_track_plot_list <- list()
for (j in seq_along(feat_groups)) {
  
  feat_group <- feat_groups[j]
  print(feat_group)
  feat_group_label <- feat_groups_labels[j]
  features_anno_file <- grep(paste0("_", feat_group), features_anno_files, value = T)
  feat_anno <- fread(file.path(features_anno_dir, features_anno_file))
  feat_anno <- feat_anno[,chrom_labs := 
                           factor(case_when(
                             V1 == "X" ~ "X",
                             V1 == "2L" ~ "2L",
                             V1 == "2R" ~ "2R",
                             V1 == "3L" ~ "3L",
                             V1 == "3R" ~ "3R",
                             V1 == "4" ~ "4",
                             V1 == "Y" ~ "Y",
                             T ~ "Unplaced Scaffolds"
                           ),
                           levels = c("X", "2L", "2R", "3L", "3R", "4", "Unplaced Scaffolds", "Y"))][
  chrom_labs %in% chromosomes_labels]
  setkey(feat_anno, chrom_labs) 
  feat_tab <- data.table(chr = feat_anno$chrom_labs,
                         chr_pos = feat_anno$V2,
                         frac = feat_anno$V7,
                         pos = seq_along(feat_anno$V1))
  
  
  
  
  chr_start_idx <- feat_tab[, .I[1], by = chr]$V1
  chr_lines <- c(0, chr_start_idx[-1], nrow(feat_tab))
  chr_ticks <- diff(chr_lines) / 2 + chr_lines[-length(chr_lines)]
  
  chr_lines2 <- chr_lines[-c(1, length(chr_lines))]
  
  yaxis_label <- feat_group_label
  track_color <- track_colors[[feat_group]]
  
  feat <- ggplot(feat_tab) +
    geom_col(aes(x = pos, y = frac), fill = track_color) +
    scale_x_continuous(breaks = chr_ticks, labels = chromosomes_labels, 
                       expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) + 
    coord_cartesian(ylim = c(0, 1)) +
    geom_vline(xintercept = chr_lines, color = "black") +
    theme_classic() +
    ylab(yaxis_label) +
    theme(axis.title.x = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.ticks.x = element_blank(),
          axis.line.y = element_blank(),
          axis.text.x =  element_blank(),
          axis.title.y = element_text(angle = 0, vjust = 0.5, hjust = 1),
          axis.ticks.length = unit(0, "pt"),
          plot.margin = margin(t = -1, r = 10, b = -1, l = 2), 
          legend.position = "none", 
          plot.title = element_text(hjust = 0, face = "italic", size = 18)
    )
  
  feat_track_plot_list[[j]] <- feat
}
feat_track_plot_list[[length(feat_track_plot_list)]] <- 
  feat_track_plot_list[[length(feat_track_plot_list)]] +
  theme(axis.text.x = element_text(size = 14, color = "black"),
        axis.ticks.x =  element_line(color = "black"),
        axis.ticks.length.x = unit(2.75, "pt"), # Restore ticks for bottom axis
        
        # Reset bottom margin to positive so we can see the labels
        plot.margin = margin(t = -1, r = 10, b = 10, l = 2) 
        
  )


feat_track_plot <- wrap_plots(plotlist = feat_track_plot_list, ncol = 1)

for (i in seq_along(geno_groups)) {
  group <- geno_groups[i]
  group_labels <- geno_groups_labels[i]
  
  print(group)
  enrich_file <- grep(pattern = paste0(group, "_"), enrich_files, value = T)
  enrich_tab <- fread(file.path(enrich_dir, enrich_file))
  
  enrich_tab <- enrich_tab[,chrom_labs := 
                     factor(case_when(
                       V1 == "X" ~ "X",
                       V1 == "2L" ~ "2L",
                       V1 == "2R" ~ "2R",
                       V1 == "3L" ~ "3L",
                       V1 == "3R" ~ "3R",
                       V1 == "4" ~ "4",
                       V1 == "Y" ~ "Y",
                       T ~ "Unplaced Scaffolds"
                     ),
                    levels = c("X", "2L", "2R", "3L", "3R", "4", "Unplaced Scaffolds", "Y"))][
  chrom_labs %in% chromosomes_labels]
  
  setkey(enrich_tab, chrom_labs) 
  
  
  
  
  ###
  plot_tab <- data.table(chr = enrich_tab$chrom_labs,
                         chr_pos = enrich_tab$V2,
                         enrich = enrich_tab$V4,
                         pos = seq_along(enrich_tab$V1)
                         
  )
  chr_start_idx <- plot_tab[, .I[1], by = chr]$V1
  chr_lines <- c(0, chr_start_idx[-1], nrow(plot_tab))
  chr_ticks <- diff(chr_lines) / 2 + chr_lines[-length(chr_lines)]
  chr_lines2 <- chr_lines[-c(1, length(chr_lines))]
  
  p <- ggplot(plot_tab) +
    geom_point(aes(x = pos, y = enrich), color = "red", size = .3, alpha = 0.5) +
    
    
    scale_x_continuous(breaks = chr_ticks, labels = chromosomes_labels,
                       expand = c(0, 0)) +
    ggtitle(group_labels) +
    geom_vline(xintercept = chr_lines2) +
    ylim(c(-4,4)) +
    ylab('log2(ChIP enrichment)') +
    theme_classic() +
    theme(axis.title.x = element_blank(),
          axis.text =  element_text(size = 18),
          axis.title = element_text(size = 18),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.title.y = element_blank(),
          legend.position = "none", 
          plot.title = element_text(hjust = 0, face = "italic", size = 15)
    )
  
  
  all_plots[[i]] <- p
  
  
}



# 1. Combine the 4 ChIP plots and the 1 feature track into a single list
final_plot_list <- all_plots
final_plot_list[[length(final_plot_list) + 1]] <- feat_track_plot

# 2. Define relative heights using the adjustable ratio


page_heights <- c(3, 3, 3, 3, 3)

# Stack them in 1 Column so everything gets full width and aligns vertically
p_grid <- cowplot::plot_grid(
  plotlist = final_plot_list, 
  ncol = 1, 
  rel_heights = page_heights,
  align = "v",
  axis = "lr"
)

# 3. Add extra margin to the left of the fully aligned grid to make space for the shared title
p_grid <- p_grid + theme(plot.margin = margin(l = 0))

# 4. Mathematically calculate the exact vertical center for the ChIP plots (top 4 out of 5)
# Total height units = 17 (3+3+3+3+5)
# ChIP plots occupy the top 12 units (from y = 5/17 up to y = 17/17)
# Middle of the ChIP plots: (5/17 + 17/17) / 2 = 11/17
y_center_chip <- 11 / 17

# 5. Draw the shared title directly onto the canvas in the newly created margin
p_page <- cowplot::ggdraw(p_grid) +
  cowplot::draw_label(
    label = "H3K9me3 enrichment",
    x = 0.04,             # Places it nicely in the left margin space
    y = y_center_chip,    # Centered specifically on the top 4 plots
    angle = 90,
    size = 18
  )




png(file.path(out_plots_dir, "Figure1A_nos_piwi_nodriver_piwikd_st4_enrich_genome_wide.png"), width = 10, height = 8, unit = "in", res = 300)

print(p_page)

dev.off()

