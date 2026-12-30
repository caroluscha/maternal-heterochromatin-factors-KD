# Organized from: raw/scripts/make_plots/piwipaper_Figure1B_nos_piwi_nodriver_piwikd_st5_enrich_genome_wide.R
# STATUS: reviewed (Dec 30, 2026)
library(dplyr)
library(ggplot2)
library(data.table)
library(cowplot)
library(patchwork)

### Directories ###
enrich_dir <- "../chip-seq/processed/enrich/20kb/"
out_plots_dir <- "../plots/"

### File names ###
enrich_files <- list.files(path = enrich_dir, pattern = "_20kb_avg.enrich4") %>%
  grep(pattern = "wholechr", invert = T, value = T)

### Open files ###

chromosomes_labels <- factor(c("X", "2L", "2R", "3L", "3R", "4", "Y"),
                              levels = c("X", "2L", "2R", "3L", "3R", "4", "Y"))

geno_groups <- c(
  "nos_emb_st5_H3K9me3", 
  "piwi_no_driver_emb_st5_H3K9me3",
  "CanS_emb_st5_H3K9me3",
  "piwi_emb_st5_H3K9me3"
)
geno_groups_labels <- c(
  "nos-Gal4 Stage 5",
  "UAS-piwi Stage 5",
  "CanS Stage 5",
  "piwi KD Stage 5"
)

all_plots <- list()

i <- 2
for (i in seq_along(geno_groups)) {
  group <- geno_groups[i]
  geno_groups_label <- geno_groups_labels[i]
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
    ggtitle(geno_groups_label) +
    geom_vline(xintercept = chr_lines2) +
    ylim(c(-4,4)) +
    ylab('log2(ChIP enrichment)') +
    theme_classic() +
    theme(axis.title.x = element_blank(),
          axis.text =  element_text(size = 18),
          axis.title = element_text(size = 18),
          
          axis.ticks.x = element_blank(),
          axis.title.y = element_blank(),
          legend.position = "none", 
          plot.title = element_text(hjust = 0, face = "italic", size = 15)
    )
  
  if (i == length(geno_groups)) {
    p <- p + theme(axis.text.x = element_text(size = 18))
  } else {
    p <- p + theme(axis.text.x = element_blank())
  }
  
  all_plots[[i]] <- p
  
  
}

# 1. Combine the 4 ChIP plots and the 1 feature track into a single list
final_plot_list <- all_plots

# 2. Define relative heights using the adjustable ratio
page_heights <- c(3, 3, 3, 3.5)

p_grid <- cowplot::plot_grid(
  plotlist = final_plot_list, 
  ncol = 1, 
  rel_heights = page_heights,
  align = "v",
  axis = "lr"
)

# 3. Add extra margin to the left of the fully aligned grid to make space for the shared title
p_grid <- p_grid + theme(plot.margin = margin(l =20))

# 4. Mathematically calculate the exact vertical center for the ChIP plots (top 4 out of 5)
# Total height units = 17 (3+3+3+3+5)
# ChIP plots occupy the top 12 units (from y = 5/17 up to y = 17/17)
# Middle of the ChIP plots: (5/17 + 17/17) / 2 = 11/17
y_center_chip <- 6 / 12

# 5. Draw the shared title directly onto the canvas in the newly created margin
p_page <- cowplot::ggdraw(p_grid) +
  cowplot::draw_label(
    label = "H3K9me3 enrichment",
    x = 0.0,             # Places it nicely in the left margin space
    y = y_center_chip,    # Centered specifically on the top 4 plots
    angle = 90,
    size = 18
  )
# 3. Output to PDF

png(file.path(out_plots_dir, "Figure1B_nos_piwi_nodriver_piwikd_st5_enrich_genome_wide.png"), width = 10, height = 6, unit = "in", res = 300)

print(p_page)

dev.off()

