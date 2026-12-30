# Organized from: raw/scripts/make_plots/piwipaper_Figure3CDE_combined_pirna_plots.R (split per figure)
# Figure 3C: piRNA differential abundance volcano, embryos (piwi KD vs nos-Gal4); cyan = piwi KD stage 4 H3K9me3+ TEs
# Input:  ../../reference/tables/nos_piwi_emb_unfer_diff_express_piRNA.txt (small RNA 12); piwi_project_TE_data_master_table.txt (integrative 01)
#         ../../reference/annotations/dmel_transposon_sequence_set.fasta.fai (TE names, setup 00)
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)

### Directories ###
tables_dir <- "../../reference/tables/"
anno_dir   <- "../../reference/annotations/"
out_dir    <- "../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
diff_express_files <- list.files(path = tables_dir, pattern = "_diff_express_piRNA.txt")
TE_list_file   <- "dmel_transposon_sequence_set.fasta.fai"
TE_master_file <- "piwi_project_TE_data_master_table.txt"
out_file       <- "Figure3C_egg_piRNA_volcano.pdf"

### Open files ###
TE_list_tab   <- fread(file.path(anno_dir, TE_list_file))
TE_list       <- sub("#.*", "", TE_list_tab$V1)
TE_master_tab <- fread(file.path(tables_dir, TE_master_file))

### Define variables ###
stages_all    <- c("emb_unfer")
stages_labels <- c("Embryos")
peak_frac     <- 0.9     # highlighted TEs = smallest set capturing 90% of piwi KD stage 4 TE peaks
peak_col      <- "piwi_emb_st4_H3K9me3_narrow_peaks"
hl_legend     <- "piwi KD st4 H3K9me3+ TEs"    # volcano legend label

# Volcano settings
x_lim          <- c(-10, 15)
y_max          <- 10   # cap -log10(p) so the strongest TEs sit at the top edge instead of being dropped
n_other_labels <- 6    # label only the most significant non-target TEs on each side

plot_theme <- theme_classic() +
  theme(axis.title  = element_text(size = 18),
        axis.text   = element_text(size = 15),
        legend.text = element_text(size = 14))

### Highlighted TEs: smallest set capturing `frac` of the piwi KD stage 4 peaks ###
top_TEs_for <- function(col, frac) {
  x <- TE_master_tab[, .(TE, peaks = get(col))]
  x[is.na(peaks), peaks := 0]
  setorder(x, -peaks)
  n_keep <- which(cumsum(x$peaks) / sum(x$peaks) >= frac)[1]
  x$TE[seq_len(n_keep)]
}

target_TEs <- top_TEs_for(peak_col, peak_frac)
message("piwi KD st4 H3K9me3+ TEs (", length(target_TEs), "): ", paste(target_TEs, collapse = ", "))

### Load data ###
de_list <- list()
for (i in seq_along(stages_all)) {
  diff_express_file <- grep(x = diff_express_files, pattern = stages_all[i], value = T)
  de_list[[i]] <- fread(file.path(tables_dir, diff_express_file))
}

### Plot 1: volcano of piRNA differential expression ###
make_volcano <- function(i) {
  tab <- de_list[[i]][Geneid %in% TE_list & !is.na(padj)]
  tab[, padj_capped := pmin(-log10(padj), y_max)]
  tab[, log2FoldChange_capped := pmax(pmin(log2FoldChange, x_lim[2]), x_lim[1])]
  tab[, bias_group := "Not Significant"]
  tab[padj <= 0.05 & log2FoldChange >= 1,  bias_group := "piwi KD Bias TEs"]
  tab[padj <= 0.05 & log2FoldChange <= -1, bias_group := "nos-Gal4 Bias TEs"]
  tab[, bias_group := factor(bias_group, levels = c("piwi KD Bias TEs", "nos-Gal4 Bias TEs", "Not Significant"))]
  
  target_tab <- tab[Geneid %in% target_TEs]
  other_tab  <- tab[!Geneid %in% target_TEs]
  other_label_tab <- other_tab[bias_group != "Not Significant"][
    order(padj), head(.SD, n_other_labels), by = bias_group]
  
  ggplot(other_tab, aes(x = log2FoldChange_capped, y = padj_capped, colour = bias_group)) +
    geom_vline(xintercept = c(-1, 1), linetype = "longdash", colour = "grey50") +
    geom_hline(yintercept = -log10(0.05), linetype = "longdash", colour = "grey50") +
    geom_point(alpha = 0.75, size = 2, show.legend = TRUE) +   # TRUE keeps keys for levels with no points
    scale_colour_manual(
      values = c("Not Significant" = "grey", "piwi KD Bias TEs" = "red", "nos-Gal4 Bias TEs" = "blue"),
      breaks = c("piwi KD Bias TEs", "nos-Gal4 Bias TEs"), drop = F, name = NULL) +
    # Highlighted TEs drawn last, on top, with a black outline
    geom_point(data = target_tab, inherit.aes = FALSE,
               aes(x = log2FoldChange_capped, y = padj_capped, fill = hl_legend),
               size = 2.5, shape = 21, colour = "black", stroke = 0.6) +
    scale_fill_manual(values = setNames("cyan", hl_legend), name = NULL) +
    geom_text_repel(data = other_label_tab, aes(label = Geneid),
                    colour = "grey30", size = 3.5, show.legend = FALSE,
                    min.segment.length = 0, segment.size = 0.3, box.padding = 0.3,
                    max.overlaps = Inf) +
    # Highlighted labels moved into the empty upper-right area with leader lines
    geom_text_repel(data = target_tab, aes(label = Geneid),
                    colour = "black", fontface = "bold", size = 3.5, show.legend = FALSE,
                    xlim = c(5, NA), ylim = c(0.5, y_max - 0.3),
                    direction = "y", hjust = 0,
                    min.segment.length = 0, segment.size = 0.3, segment.colour = "grey40",
                    box.padding = 0.25, max.overlaps = Inf) +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)),
           fill   = guide_legend(override.aes = list(size = 3))) +
    coord_cartesian(xlim = x_lim, ylim = c(0, y_max), clip = "off") +
    labs(x = "piRNA log2 Fold Change", y = "-log10(Adjusted p-value)") +
    plot_theme +
    theme(legend.position        = "inside",
          legend.position.inside = c(0.02, 0.98),
          legend.justification   = c(0, 1),
          legend.direction       = "vertical",
          legend.spacing.y       = unit(0, "cm"),
          legend.margin          = margin(0, 0, 0, 0),
          legend.background      = element_blank(),
          legend.key             = element_blank(),
          legend.text            = element_text(size = 12))
}

### Plot and save ###
volcano_plot <- make_volcano(1) +
  plot_annotation(title = "Embryos", theme = theme(plot.title = element_text(size = 20, face = "italic", hjust = 0.5)))

ggsave(file.path(out_dir, out_file), plot = volcano_plot, device = cairo_pdf,
       width = 5, height = 5, units = "in")
