# Organized from: raw/scripts/make_plots/nos_piwi_absolute_h3k9me3_enrich_and_peaks_vs_piRNA_cor.R (split per figure)
# Figure S10: stage 4 and 5 H3K9me3 peak counts vs ovarian and egg piRNA abundance per TE family, by genotype
# Correlation as in the original script: Pearson (cor.test method = "spearman"; the plot label says rho)
# Input:  ../chip-seq/processed/enrich/featcounts/<condition>_..._repeat_chip_avg.enrich4 (ChIP 08a)
#         ../../reference/tables/pirna_rel_abu_table_avg.txt (small RNA 11a); piwi_project_TE_data_master_table.txt (integrative 01)
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ggplot2)
library(patchwork)

### Directories ###
tables_dir <- "../../reference/tables/"
enrich_dir <- "../chip-seq/processed/enrich/featcounts/"
anno_dir <- "../../reference/annotations/"
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = F)

### Files ###
enrich_files <- list.files(enrich_dir, pattern = "_repeat_chip_avg.enrich4")
piRNA_abu_file <- "pirna_rel_abu_table_avg.txt"
master_file <- "piwi_project_TE_data_master_table.txt"
TE_list_file <- "dmel_TE_list_table.txt"


### Open files ###
TE_list_tab <- fread(file.path(anno_dir ,TE_list_file))
pirna_tab <- fread(file.path(tables_dir, piRNA_abu_file))
peaks_tab <- fread(file.path(tables_dir, master_file))

### Add ChIP enrichment to mastertable ###
nosst4_enrich_file <- grep("nos_emb_st4_H3K9me3", enrich_files, value = T)
nosst4_enrich <- fread(file.path(enrich_dir, nosst4_enrich_file))[V1 %in% TE_list_tab$TE]
TE_list <- intersect(TE_list_tab$TE, nosst4_enrich$V1)
nosst4_enrich <- nosst4_enrich[, V1 := factor(V1, levels = TE_list)]
setorder(nosst4_enrich, V1)

nosst5_enrich_file <- grep("nos_emb_st5_H3K9me3", enrich_files, value = T)
nosst5_enrich <- fread(file.path(enrich_dir, nosst5_enrich_file))
nosst5_enrich <- nosst5_enrich[V1 %in% TE_list][, V1 := factor(V1, levels = TE_list)]
setorder(nosst5_enrich, V1)

piwist4_enrich_file <- grep("piwi_emb_st4_H3K9me3", enrich_files, value = T)
piwist4_enrich <- fread(file.path(enrich_dir, piwist4_enrich_file))
piwist4_enrich <- piwist4_enrich[V1 %in% TE_list][, V1 := factor(V1, levels = TE_list)]
setorder(piwist4_enrich, V1)

piwist5_enrich_file <- grep("piwi_emb_st5_H3K9me3", enrich_files, value = T)
piwist5_enrich <- fread(file.path(enrich_dir, piwist5_enrich_file))
piwist5_enrich <- piwist5_enrich[V1 %in% TE_list][, V1 := factor(V1, levels = TE_list)]
setorder(piwist5_enrich, V1)

master_table <- data.table(TE = c(TE_list, TE_list),
                           genotype = c(rep("nos", length.out = length(TE_list)), rep("piwi", length.out = length(TE_list))),
                           st4_chip = c(nosst4_enrich$V4, piwist4_enrich$V4),
                           st5_chip = c(nosst5_enrich$V4, piwist5_enrich$V4)
)

### Add number of H3K9me3 peaks to mastertable (nos = control peaks, piwi = piwi KD peaks) ###
peaks_tab <- peaks_tab[TE %in% TE_list][, TE := factor(TE, levels = TE_list)]
peaks_tab <- merge(data.table(TE = factor(TE_list, levels = TE_list)), peaks_tab, by = "TE", all.x = TRUE)
setorder(peaks_tab, TE)

master_table[, st4_peaks := c(peaks_tab$control_master_emb_st4_H3K9me3_narrow_peaks, peaks_tab$piwi_emb_st4_H3K9me3_narrow_peaks)][
  , st5_peaks := c(peaks_tab$control_master_emb_st5_H3K9me3_narrow_peaks, peaks_tab$piwi_emb_st5_H3K9me3_narrow_peaks)
]
master_table[is.na(st4_peaks), st4_peaks := 0][is.na(st5_peaks), st5_peaks := 0]

### Add piRNA abundance to mastertable ###
pirna_tab <- pirna_tab[TE %in% TE_list][,TE := factor(TE, levels = TE_list)]
setorder(pirna_tab, TE)
stopifnot(identical(as.character(pirna_tab$TE), TE_list))

master_table[, ova_pirna := c(pirna_tab$nos_ova, pirna_tab$piwi_ova)][
  , emb_pirna := c(pirna_tab$nos_emb_unfer, pirna_tab$piwi_emb_unfer)
]

# ---------------------------------------------------------
# 1. Define the plotting function
# ---------------------------------------------------------
make_cor_plot <- function(df, x_var, y_var, x_lab, y_lab) {
  
  # Subset the data by genotype
  df_nos <- df[df$genotype == "nos", ]
  df_piwi <- df[df$genotype == "piwi", ]
  
  # Calculate Spearman correlation for 'nos'
  cor_nos <- cor.test(df_nos[[x_var]], df_nos[[y_var]], method = "spearman", exact = FALSE)
  rho_nos <- round(cor_nos$estimate, 3)
  p_nos_fmt <- ifelse(cor_nos$p.value < 0.001, "< 0.001", paste0("= ", signif(cor_nos$p.value, 3)))
  
  # Calculate Spearman correlation for 'piwi'
  cor_piwi <- cor.test(df_piwi[[x_var]], df_piwi[[y_var]], method = "spearman", exact = FALSE)
  rho_piwi <- round(cor_piwi$estimate, 3)
  p_piwi_fmt <- ifelse(cor_piwi$p.value < 0.001, "< 0.001", paste0("= ", signif(cor_piwi$p.value, 3)))
  
  # Combine into a single two-line label
  stats_label <- paste0("nos: rho = ", rho_nos, ", p ", p_nos_fmt, "\n",
                        "piwi: rho = ", rho_piwi, ", p ", p_piwi_fmt)
  
  # Build the ggplot
  p <- ggplot(df, aes(x = .data[[x_var]], y = .data[[y_var]])) +
    
    geom_point(aes(color = genotype), size = 2, alpha = 0.6) +
    
    geom_smooth(aes(color = genotype), method = "lm", se = TRUE) +
    
    annotate("text", x = -Inf, y = Inf, label = stats_label,
             hjust = -0.05, vjust = 1.5, size = 4.5, fontface = "bold") +
    
    labs(x = x_lab, y = y_lab) +
    scale_color_manual(values = c("nos" = "darkblue", "piwi" = "darkred")) +
    theme_classic(base_size = 14)
  
  return(p)
}

# ---------------------------------------------------------
# 2. Plot
# ---------------------------------------------------------
p5 <- make_cor_plot(master_table, x_var = "st4_peaks", y_var = "ova_pirna",
                    x_lab = "Stage 4 H3K9me3 Peaks", y_lab = "Ovarian piRNA")

p6 <- make_cor_plot(master_table, x_var = "st4_peaks", y_var = "emb_pirna",
                    x_lab = "Stage 4 H3K9me3 Peaks", y_lab = "Embryonic piRNA")

p7 <- make_cor_plot(master_table, x_var = "st5_peaks", y_var = "ova_pirna",
                    x_lab = "Stage 5 H3K9me3 Peaks", y_lab = "Ovarian piRNA")

p8 <- make_cor_plot(master_table, x_var = "st5_peaks", y_var = "emb_pirna",
                    x_lab = "Stage 5 H3K9me3 Peaks", y_lab = "Embryonic piRNA")

# Column 1 = Stage 4 (p5, p6), Column 2 = Stage 5 (p7, p8)
final_plot <- (p5 | p7) /
  (p6 | p8) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(paste0(out_dir, "FigureS10_H3K9me3_peaks_vs_piRNA.pdf"),
       plot = final_plot, device = "pdf", width = 10, height = 9, units = "in")
