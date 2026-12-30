# Organized from: raw/scripts/make_plots/piwipaper_Figure4E_maternal_decay_volcano.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(patchwork)

### Directories ###
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
diff_express_files <- list.files(path = tables_dir, pattern = "_diff_express_all_star.txt") %>%
  grep(pattern = "sRNA", invert = T, value = T)
coding_gene_list_file <- "dmel-all-r6.61_coding_genes_only.bed"
maternal_decay_gene_list_file <- "maternal_decay_only_gene_list.txt"
out_file <- "Figure4E_maternal_decay_volcano_piwi_vs_nos.png"

### Open files ###
coding_gene_list_tab <- fread(file.path(anno_dir, "feature_beds", coding_gene_list_file))
maternal_decay_gene_list <- fread(file.path(tables_dir, maternal_decay_gene_list_file))[[1]]

### Define variables ###
coding_gene_list <- sub(x = coding_gene_list_tab$V10, pattern = ".*Name=", replacement = "") %>%
  sub(pattern = ";.*", replacement = "")

stages_all    <- c("ova", "emb_st2_3", "emb_st4E", "emb_st4L")
stages_labels <- c("Ovaries", "Embryo Stage 2/3", "Embryo Stage 4E", "Embryo Stage 4L")
target_genes  <- c("piwi")   # internal control: should be strongly down in piwi KD

# Sign convention: positive log2FC = higher in piwi KD (same as the piRNA volcano).
# If your genotype tables were run as nos / piwi, set this to TRUE to flip the sign.
flip_sign <- FALSE

x_lim <- c(-10, 10)
y_max <- 20          # cap -log10(padj); stronger genes sit at the top edge instead of being dropped

### Find the piwi KD vs nos-Gal4 table for one stage ###
# Genotype comparison at a single stage: file name mentions nos, piwi and the stage,
# and is NOT a stage-vs-stage comparison (those contain "_vs_emb_").
find_genotype_file <- function(stge) {
  f <- diff_express_files
  f <- f[grepl("nos", f) & grepl("piwi", f) & grepl(stge, f, fixed = TRUE)]
  f <- f[!grepl("_vs_emb_", f)]
  if (length(f) != 1) {
    stop("Expected 1 piwi-vs-nos file for '", stge, "', found ", length(f), ": ",
         paste(f, collapse = ", "),
         "\nEdit find_genotype_file() or set the file name directly.")
  }
  f
}

plot_list <- list()

for (i in seq_along(stages_all)) {
  stge <- stages_all[i]
  stage_label <- stages_labels[i]
  
  diff_express_file <- find_genotype_file(stge)
  message(stage_label, ": ", diff_express_file)
  
  gene_tab <- fread(file.path(tables_dir, diff_express_file))[Geneid %in% coding_gene_list & !is.na(padj)]
  if (flip_sign) gene_tab[, log2FoldChange := -log2FoldChange]
  
  gene_tab[, padj_capped := pmin(-log10(padj), y_max)]
  gene_tab[, log2FoldChange_capped := pmax(pmin(log2FoldChange, x_lim[2]), x_lim[1])]
  
  gene_tab[, bias_group := "Not Significant"]
  gene_tab[padj <= 0.05 & log2FoldChange >= 1,  bias_group := "piwi KD bias genes"]
  gene_tab[padj <= 0.05 & log2FoldChange <= -1, bias_group := "nos-Gal4 bias genes"]
  
  md_tab     <- gene_tab[Geneid %in% maternal_decay_gene_list]
  other_tab  <- gene_tab[!Geneid %in% maternal_decay_gene_list]
  target_tab <- gene_tab[Geneid %in% target_genes]
  
  p <- ggplot(other_tab, aes(x = log2FoldChange_capped, y = padj_capped, colour = bias_group)) +
    geom_vline(xintercept = c(-1, 1), linetype = "longdash", colour = "grey50") +
    geom_hline(yintercept = -log10(0.05), linetype = "longdash", colour = "grey50") +
    
    # All other coding genes
    geom_point(alpha = 0.5, size = 1.5) +
    scale_colour_manual(
      values = c("Not Significant" = "grey", "piwi KD bias genes" = "red", "nos-Gal4 bias genes" = "blue"),
      drop = F, name = NULL) +
    
    # Maternal decay genes on top, gold with a black outline
    geom_point(data = md_tab, size = 2.2, shape = 21,
               fill = "gold", colour = "black", stroke = 0.4) +
    
    # piwi as an internal control for the knockdown
    geom_point(data = target_tab, size = 3, shape = 21,
               fill = "cyan", colour = "black", stroke = 0.6) +
    geom_text_repel(data = target_tab, aes(label = Geneid),
                    colour = "black", fontface = "bold.italic", size = 4.5, show.legend = FALSE,
                    min.segment.length = 0, box.padding = 0.5, nudge_y = 1) +
    
    coord_cartesian(xlim = x_lim, ylim = c(0, y_max)) +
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
  grp = factor(c("piwi KD bias genes", "nos-Gal4 bias genes", "Maternal decay genes"),
               levels = c("piwi KD bias genes", "nos-Gal4 bias genes", "Maternal decay genes"))
)

manual_legend <- ggplot(dummy_legend_data, aes(x = x, y = y, fill = grp)) +
  geom_point(alpha = 0, shape = 21) +
  scale_fill_manual(values = c("piwi KD bias genes" = "red", "nos-Gal4 bias genes" = "blue",
                               "Maternal decay genes" = "gold"),
                    name = NULL) +
  guides(fill = guide_legend(override.aes = list(alpha = 1, size = 5,
                                                 colour = c("red", "blue", "black")))) +
  theme_void() +
  theme(legend.position = "bottom",
        legend.direction = "horizontal",
        legend.text = element_text(size = 14),
        legend.key.size = unit(0.6, "cm"))

### Layout ###
# One row of panels (one per stage) with the shared legend underneath
panel_names <- LETTERS[seq_along(plot_list)]
layout_design <- paste0("\n", paste(panel_names, collapse = ""), "\n",
                        strrep("L", length(plot_list)), "\n")

final_plot <- wrap_plots(c(setNames(plot_list, panel_names), list(L = manual_legend))) +
  plot_layout(design = layout_design, heights = c(1, 0.001))


ggsave(file.path(out_dir, out_file),
       plot = final_plot, device = png,   # cairo renders the ± symbol
       width = 5 * length(plot_list), height = 6, units = "in", res = 300)
