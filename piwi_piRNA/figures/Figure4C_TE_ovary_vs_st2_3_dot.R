# Organized from: raw/scripts/make_plots/piwipaper_Figure4C_nos_piwi_ova_emb_st2_3_TPM_dot.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ggplot2)
library(ggrepel)

### Directories ###
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"
out_dir <- "../plots/"

### Files ###
TPM_file <- "nos_piwi_TE_TPM_TEgeno_gene_sum_norm_avg.txt"
TE_list_file <- "dmel_TE_list_table.txt"
out_file <- "Figure4C_nos_piwi_ova_emb_st2_3_TPM_dot.pdf"

# Same 14 TEs highlighted in Figure 3
target_TEs <- c("F-element", "Doc", "R1A1-element", "roo", "HMS-Beagle", "3S18",
                "Rt1b", "opus", "mdg3", "copia", "297", "GATE",
                "Stalker4", "baggins")

### Open Files ###
TPM_tab <- fread(file.path(tables_dir, TPM_file))
setnames(TPM_tab, "Geneid", "TE")
TE_list_tab <- fread(file.path(anno_dir, TE_list_file))
TPM_tab <- TPM_tab[TE %in% TE_list_tab$TE]

plot_tab <- data.table(TE = c(TPM_tab$TE, TPM_tab$TE),
                       ova_TPM = c(TPM_tab$nos_ova, TPM_tab$piwi_ova),
                       emb_st2_3_TPM = c(TPM_tab$nos_emb_st2_3, TPM_tab$piwi_emb_st2_3),
                       genotype = rep(c("nos", "piwi"), each = nrow(TPM_tab)),
                       color_label = rep(c("blue", "red"), each = nrow(TPM_tab)),
                       fill_label = rep(c("skyblue", "pink"), each = nrow(TPM_tab)))

target_TEs_plot_tab <- plot_tab[TE %in% target_TEs]

### Plot area and label placement (adjust these if columns overlap points) ###
# Points lie along the diagonal, so the top-left and bottom-right corners are empty.
x_lim <- c(-4, 19)
y_lim <- c(-6, 15)
nos_label_xlim  <- c(NA, 3);  nos_label_ylim  <- c(6, 14.5)   # blue column, top-left, right-aligned
piwi_label_xlim <- c(13, NA); piwi_label_ylim <- c(0, 9)      # red column, bottom-right, left-aligned
label_size <- 3.3

p <- ggplot(plot_tab, aes(x = ova_TPM, y = emb_st2_3_TPM)) +
  # Regression lines first so the points sit on top
  geom_smooth(method = "lm", aes(color = color_label, fill = fill_label)) +
  geom_point(size = 2, alpha = 0.8, aes(color = color_label)) +
  # Top 15 rings drawn last so they stay visible
  geom_point(data = target_TEs_plot_tab,
             aes(color = "cyan"), shape = 1, size = 2.5, stroke = 1.2) +
  
  scale_color_identity(guide = "legend",
                       name = NULL,
                       breaks = c("blue", "red", "cyan"),
                       labels = c("nos-Gal4", "piwi KD", "piwi KD st4 H3K9me3+ TEs")) +
  scale_fill_identity(guide = "none") +
  guides(color = guide_legend(override.aes = list(
    shape = c(16, 16, 1),
    size = c(2, 2, 4),
    linetype = c(1, 1, 0)
  ))) +
  
  # nos-Gal4 labels: right-aligned column in the empty top-left corner
  geom_text_repel(data = target_TEs_plot_tab[genotype == "nos"],
                  aes(label = TE, colour = color_label),
                  xlim = nos_label_xlim, ylim = nos_label_ylim,
                  direction = "y", hjust = 1,
                  fontface = "bold", size = label_size, show.legend = FALSE,
                  min.segment.length = 0, box.padding = 0.15,
                  segment.size = 0.25, segment.alpha = 0.6, max.overlaps = Inf) +
  
  # piwi KD labels: left-aligned column in the empty bottom-right corner
  geom_text_repel(data = target_TEs_plot_tab[genotype == "piwi"],
                  aes(label = TE, colour = color_label),
                  xlim = piwi_label_xlim, ylim = piwi_label_ylim,
                  direction = "y", hjust = 0,
                  fontface = "bold", size = label_size, show.legend = FALSE,
                  min.segment.length = 0, box.padding = 0.15,
                  segment.size = 0.25, segment.alpha = 0.6, max.overlaps = Inf) +
  
  coord_cartesian(xlim = x_lim, ylim = y_lim, clip = "off") +
  ylab("Embryo St2/3 Expression\n(log2 TPM)") + xlab("Ovaries Expression\n(log2 TPM)") +
  theme_classic() +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        # Legend in the bottom-right corner, below the red label column
        legend.position = "inside",
        legend.position.inside = c(0.98, 0.02),   # ggplot2 < 3.5: use legend.position = c(0.98, 0.02)
        legend.justification = c(1, 0),
        legend.key.size = unit(.5, "cm"),
        legend.text = element_text(size = 12))


ggsave(file.path(out_dir, out_file),
       plot = p,
       device = "pdf",
       width = 6.5, height = 6, units = "in")