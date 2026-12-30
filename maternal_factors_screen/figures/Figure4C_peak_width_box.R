# Organized from: raw/scripts/make_plots/RNAipaper_Figure4C_peak_width_bar.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ggplot2)

### Directories ###
peaks_dir <- "../chip-seq/processed/peaks"
out_dir <- "../plots/"

genotypes <- c("nos_emb_st5_H3K9me3_narrow",
               "HP1a_emb_st5_H3K9me3_narrow",
               "bon_emb_st5_H3K9me3_narrow",
               "CG14438_emb_st5_H3K9me3_narrow",
               "Add_emb_st5_H3K9me3_narrow"
)

genotype_labels <- c(
  "nos_emb_st5_H3K9me3_narrow"     = "nos-Gal4", 
  "CG14438_emb_st5_H3K9me3_narrow" = "sov",
  "bon_emb_st5_H3K9me3_narrow"     = "bon",
  "HP1a_emb_st5_H3K9me3_narrow"    = "HP1a",
  "Add_emb_st5_H3K9me3_narrow"     = "Add"
)
fill_colors <- c("skyblue", "pink2", "pink2", "pink2", "pink2")

all_peak_widths_tab <- data.table()
for (i in seq_along(genotypes)){
  geno <- genotypes[i]
  fill_col <- fill_colors[i]
  peak_file <- paste0(geno, "_peaks.narrowPeak")
  peaks <- fread(file.path(peaks_dir, geno, peak_file))
  peak_widths_tab <- data.table(Genotype = geno,
                                peak_width = peaks$V3 - peaks$V2,
                                fill_color = fill_col)
  
  all_peak_widths_tab <- rbind(all_peak_widths_tab, peak_widths_tab)
}

all_peak_widths_tab[, Genotype := factor(Genotype, levels = genotypes)]

### Control stage 4 median (nos-Gal4 st4) ###
ctrl_st4 <- "nos_emb_st4_H3K9me3_narrow"
ctrl_st4_peaks <- fread(file.path(peaks_dir, ctrl_st4, paste0(ctrl_st4, "_peaks.narrowPeak")))
ctrl_st4_median <- median(ctrl_st4_peaks$V3 - ctrl_st4_peaks$V2)

width_plot_bar <- ggplot(all_peak_widths_tab, aes(x = Genotype, y = peak_width, fill = fill_color)) +
  geom_boxplot() +
  geom_hline(data = data.frame(yint = ctrl_st4_median, lab = "nos-Gal4 stage 4 median peak width"),
             aes(yintercept = yint, linetype = lab),
             linewidth = 0.8, color = "red") +
  scale_linetype_manual(name = NULL, values = "dashed") +
  scale_x_discrete(labels = genotype_labels) +
  scale_fill_identity() +
  ylab("Peak Width (bp)") +
  ggtitle("Stage 5 embryos") +
  scale_y_continuous(limits = c(0, 7000), breaks = seq(0, 7000, by = 1000)) +
  theme_classic() +
  theme(axis.title.x = element_blank(),
        axis.text = element_text(size = 14),
        axis.title.y = element_text(size = 16),
        plot.title = element_text(size = 16, hjust = 0),
        legend.position = "bottom",
        legend.text = element_text(size = 12),
        legend.key.width = unit(1.5, "cm"),
        legend.box.spacing = unit(0, "pt"))
width_plot_bar

out_file <- "Figure4C_HP1a_bon_Add_sov_peak_width_box.pdf"

ggsave(file.path(out_dir, out_file),
       plot = width_plot_bar,
       width = 8, height = 6, units = "in", device = "pdf"
)

