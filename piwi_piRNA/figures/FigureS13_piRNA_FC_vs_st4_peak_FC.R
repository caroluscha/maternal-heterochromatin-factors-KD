# Figure S13: piRNA changes vs stage-4 H3K9me3 peak-number changes (ovaries, unfertilized eggs)
# Input:  ../../reference/tables/piwi_project_TE_data_master_table.txt (integrative 01)
#         ../../reference/tables/nos_piwi_<tissue>_diff_express_piRNA.txt (small RNA 12)
# Output: ../plots/FigureS13_piRNA_FC_vs_st4_peak_FC_scatter.pdf
library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
diff_express_files <- list.files(path = tables_dir, pattern = "_diff_express_piRNA.txt")
TE_master_file <- "piwi_project_TE_data_master_table.txt"
out_file <- "FigureS13_piRNA_FC_vs_st4_peak_FC_scatter.pdf"

### Open files ###
TE_master_tab <- fread(file.path(tables_dir, TE_master_file))

### Define variables ###
stages_all    <- c("ova", "emb_unfer")
stages_labels <- c("Ovaries", "Embryos")
min_baseMean  <- 50     # drop low-abundance piRNA TEs; their fold changes are mostly noise
min_peaks     <- 10     # TEs need >= this many stage 4 peaks (control + piwi KD combined);
# TEs with ~0 peaks in both give meaningless peak fold changes
peak_frac     <- 0.9    # highlighted TEs: smallest set capturing 90% of stage 4 TE peaks in either genotype

ctl_col  <- "control_master_emb_st4_H3K9me3_narrow_peaks"
piwi_col <- "piwi_emb_st4_H3K9me3_narrow_peaks"

### Highlighted TEs (same rule as the Figure 3 bar plot) ###
top_TEs_for <- function(col, frac) {
  x <- TE_master_tab[, .(TE, peaks = get(col))]
  x[is.na(peaks), peaks := 0]
  setorder(x, -peaks)
  x$TE[seq_len(which(cumsum(x$peaks) / sum(x$peaks) >= frac)[1])]
}
target_TEs <- union(top_TEs_for(piwi_col, peak_frac), top_TEs_for(ctl_col, peak_frac))
message("Highlighted TEs (", length(target_TEs), "): ", paste(target_TEs, collapse = ", "))

### Stage 4 peak fold change per TE: log2((piwi KD + 1) / (control + 1)) ###
# Peaks per Mb would give the same value, since TE length cancels in the ratio
peak_tab <- TE_master_tab[, .(TE, ctl_peaks = get(ctl_col), piwi_peaks = get(piwi_col))]
peak_tab[is.na(ctl_peaks), ctl_peaks := 0]
peak_tab[is.na(piwi_peaks), piwi_peaks := 0]
peak_tab[, peak_log2FC := log2((piwi_peaks + 1) / (ctl_peaks + 1))]
peak_tab <- peak_tab[ctl_peaks + piwi_peaks >= min_peaks]
peak_tab[, highlight := TE %in% target_TEs]

### Combine with piRNA fold changes and run Spearman per tissue ###
fc_list <- list(); stat_list <- list()
for (i in seq_along(stages_all)) {
  diff_express_file <- grep(x = diff_express_files, pattern = stages_all[i], value = T)
  diff_express_tab <- fread(file.path(tables_dir, diff_express_file))
  
  # log2FoldChange > 0 = higher in piwi KD
  fc_tab <- merge(diff_express_tab[, .(TE = Geneid, log2FoldChange, baseMean)], peak_tab, by = "TE")
  fc_tab <- fc_tab[!is.na(log2FoldChange) & baseMean >= min_baseMean]
  fc_tab[, stage := stages_labels[i]]
  
  sp <- suppressWarnings(cor.test(fc_tab$peak_log2FC, fc_tab$log2FoldChange, method = "spearman"))
  stat_list[[i]] <- data.table(stage = stages_labels[i], n = nrow(fc_tab),
                               rho = unname(sp$estimate), p = sp$p.value)
  fc_list[[i]] <- fc_tab
}
fc_all   <- rbindlist(fc_list)
stat_all <- rbindlist(stat_list)

fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))
stat_all[, label := paste0("Spearman ρ = ", sprintf("%.2f", rho), "\np = ", fmt_p(p), "\nn = ", n)]

### Plot: one panel per tissue, same axes in both ###
x_lim <- range(fc_all$peak_log2FC) + c(-0.3, 0.3)
y_lim <- range(fc_all$log2FoldChange) + c(-0.3, 1.5)

plot_theme <- theme_classic() +
  theme(axis.title = element_text(size = 18),
        axis.text  = element_text(size = 15),
        plot.title = element_text(size = 18, face = "italic", hjust = 0))

plot_list <- list()
for (i in seq_along(stages_labels)) {
  d  <- fc_all[stage == stages_labels[i]]
  st <- stat_all[stage == stages_labels[i]]
  
  plot_list[[i]] <- ggplot(d, aes(x = peak_log2FC, y = log2FoldChange)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_point(data = d[highlight == FALSE], size = 1.8, alpha = 0.6, colour = "grey50") +
    geom_point(data = d[highlight == TRUE], size = 2.5, shape = 21,
               fill = "cyan", colour = "black", stroke = 0.6) +
    geom_text_repel(data = d[highlight == TRUE], aes(label = TE), size = 3.5, fontface = "bold",
                    min.segment.length = 0, segment.size = 0.3, max.overlaps = Inf) +
    annotate("text", x = x_lim[1], y = y_lim[2], label = st$label,
             hjust = 0, vjust = 1, size = 4.5, lineheight = 0.9) +
    coord_cartesian(xlim = x_lim, ylim = y_lim) +
    ggtitle(stages_labels[i]) +
    labs(x = "Stage 4 H3K9me3 peaks\nlog2(piwi KD / Control)",
         y = "piRNA log2 Fold Change\n(piwi KD / nos-Gal4)") +
    plot_theme
}

final_plot <- wrap_plots(plot_list, nrow = 1)

ggsave(file.path(out_dir, out_file),
       plot = final_plot, device = cairo_pdf,   # cairo renders the Greek rho
       width = 10, height = 5.5, units = "in")