# Organized from: raw/scripts/make_plots/piwipaper_Figure4B_diff_TE_express_volcano.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ggplot2)
library(patchwork)
library(ggrepel)

### Directories ###
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
TE_list_file <- "dmel_TE_list_table.txt"
out_file <- "Figure4B_TE_diff_express_volcano.pdf"

### Open files ###
TE_list_tab <- fread(file.path(anno_dir, TE_list_file))
TE_list <- TE_list_tab[[1]]

### Define variables ###
stages_all    <- c("ova", "emb_st2_3")
stages_labels <- c("Ovaries", "Embryo Stage 2/3")

# Same 14 TEs highlighted in Figure 3
target_TEs <- c("F-element", "Doc", "R1A1-element", "roo", "HMS-Beagle", "3S18",
                "Rt1b", "opus", "mdg3", "copia", "297", "GATE",
                "Stalker4", "baggins")

x_lim <- c(-10, 15)
y_max <- 100         # cap -log10(padj); stronger TEs sit at the top edge
n_other_labels <- 6  # label only the most significant non-target TEs on each side

# Where the 14 target labels go: a tidy column in the empty upper-left area
target_label_xlim <- c(NA, -3)
target_label_ylim <- c(15, y_max - 3)

plot_list <- list()

for (i in seq_along(stages_all)) {
  stge <- stages_all[i]
  stage_label <- stages_labels[i]
  
  diff_express_file <- paste0("nos_piwi_", stge, "_diff_express_all_star.txt")
  diff_express_tab <- fread(file.path(tables_dir, diff_express_file))
  
  TE_tab <- diff_express_tab[Geneid %in% TE_list & !is.na(padj)]
  TE_tab[, padj_capped := pmin(-log10(padj), y_max)]
  TE_tab[, log2FoldChange_capped := pmax(pmin(log2FoldChange, x_lim[2]), x_lim[1])]
  
  TE_tab[, bias_group := "Not Significant"]
  TE_tab[padj <= 0.05 & log2FoldChange >= 1,  bias_group := "piwi KD bias TEs"]
  TE_tab[padj <= 0.05 & log2FoldChange <= -1, bias_group := "nos-Gal4 bias TEs"]
  TE_tab[, bias_group := factor(bias_group,
                                levels = c("Not Significant", "piwi KD bias TEs", "nos-Gal4 bias TEs"))]
  setorder(TE_tab, bias_group)   # grey drawn first, coloured on top
  
  target_TE_tab <- TE_tab[Geneid %in% target_TEs]
  other_TE_tab  <- TE_tab[!Geneid %in% target_TEs]
  
  # Non-target labels: only the most significant TEs on each side
  other_label_tab <- other_TE_tab[bias_group != "Not Significant"][
    order(padj), head(.SD, n_other_labels), by = bias_group]
  
  p <- ggplot(other_TE_tab, aes(x = log2FoldChange_capped, y = padj_capped, colour = bias_group)) +
    geom_vline(xintercept = c(-1, 1), linetype = "longdash", colour = "grey50") +
    geom_hline(yintercept = -log10(0.05), linetype = "longdash", colour = "grey50") +
    
    geom_point(size = 2, alpha = 0.8) +
    scale_colour_manual(
      values = c("Not Significant" = "grey", "piwi KD bias TEs" = "red", "nos-Gal4 bias TEs" = "blue"),
      drop = F, name = NULL) +
    
    # The 14 Figure 3 TEs on top, cyan with a black outline
    geom_point(data = target_TE_tab, size = 2.5, shape = 21,
               fill = "cyan", colour = "black", stroke = 0.6) +
    
    # Most significant non-target TEs: plain grey labels
    geom_text_repel(data = other_label_tab, aes(label = Geneid),
                    colour = "grey30", size = 3.5, show.legend = FALSE,
                    min.segment.length = 0, segment.size = 0.3, box.padding = 0.3,
                    max.overlaps = Inf) +
    
    # The 14 target labels: one right-aligned column in the empty upper-left area
    geom_text_repel(data = target_TE_tab, aes(label = Geneid),
                    colour = "black", fontface = "bold", size = 3.5, show.legend = FALSE,
                    xlim = target_label_xlim, ylim = target_label_ylim,
                    direction = "y", hjust = 1,
                    min.segment.length = 0, segment.size = 0.3, segment.colour = "grey40",
                    box.padding = 0.25, max.overlaps = Inf) +
    
    coord_cartesian(xlim = x_lim, ylim = c(0, y_max), clip = "off") +
    ggtitle(stage_label) +
    ylab("-log10(adjusted p-value)") + xlab("log2 Fold Change\n(piwi KD / nos-Gal4)") +
    theme_classic() +
    theme(axis.title = element_text(size = 18),
          axis.text  = element_text(size = 15),
          plot.title = element_text(size = 18, face = "italic", hjust = 0),
          legend.position = "none")
  
  plot_list[[i]] <- p
}

### Shared legend ###
dummy_legend_data <- data.frame(
  x = 1:3, y = 1:3,
  grp = factor(c("piwi KD bias TEs", "nos-Gal4 bias TEs", "piwi KD st4 H3K9me3+ TEs"),
               levels = c("piwi KD bias TEs", "nos-Gal4 bias TEs", "piwi KD st4 H3K9me3+ TEs"))
)

manual_legend <- ggplot(dummy_legend_data, aes(x = x, y = y, fill = grp)) +
  geom_point(alpha = 0, shape = 21) +
  scale_fill_manual(values = c("piwi KD bias TEs" = "red", "nos-Gal4 bias TEs" = "blue",
                               "piwi KD st4 H3K9me3+ TEs" = "cyan"),
                    name = NULL) +
  guides(fill = guide_legend(override.aes = list(alpha = 1, size = 5,
                                                 colour = c("red", "blue", "black")))) +
  theme_void() +
  theme(legend.position = "bottom",
        legend.direction = "horizontal",
        legend.text = element_text(size = 14),
        legend.key.size = unit(0.6, "cm"))

### Layout ###
layout_design <- "
AB
LL
"

final_plot <- wrap_plots(A = plot_list[[1]], B = plot_list[[2]], L = manual_legend) +
  plot_layout(design = layout_design, heights = c(1, 0.001))


ggsave(file.path(out_dir, out_file),
       plot = final_plot, device = "pdf",
       width = 10, height = 5.5, units = "in")