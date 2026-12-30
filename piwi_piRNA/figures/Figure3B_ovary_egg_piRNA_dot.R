# Organized from: raw/scripts/make_plots/piwipaper_Figure3B_nos_piwi_ova_emb_piRNA_CPM_dot.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ggplot2)
library(ggrepel)

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../plots/"

### Files ###
CPM_file <- "pirna_rel_abu_table_avg.txt"
out_file <- "Figure3B_nos_piwi_ova_emb_pirna_CPM_dot.pdf"

# Top 14 TEs by piwi KD stage 4 H3K9me3 peaks (same TEs as the Figure 3 bar plot)
target_TEs <- c("F-element", "Doc", "R1A1-element", "roo", "HMS-Beagle", "3S18",
                "Rt1b", "opus", "mdg3", "copia", "297", "GATE",
                "Stalker4", "baggins")

### Open Files ###
CPM_tab <- fread(file.path(tables_dir, CPM_file))

plot_tab <- data.table(TE = c(CPM_tab$TE, CPM_tab$TE),
                       ova_CPM = c(CPM_tab$nos_ova, CPM_tab$piwi_ova),
                       emb_CPM = c(CPM_tab$nos_emb_unfer, CPM_tab$piwi_emb_unfer),
                       genotype = rep(c("nos", "piwi"), each = nrow(CPM_tab)),
                       color_label = rep(c("blue", "red"), each = nrow(CPM_tab)),
                       fill_label = rep(c("skyblue", "pink"), each = nrow(CPM_tab)))

target_TEs_plot_tab <- plot_tab[TE %in% target_TEs]

### Plot limits ###
# Extra room on the left (blue label column) and right (red label column)
x_lim <- c(-0.5, 22)
y_lim <- c(-1, 18)
label_size <- 3.3   # 14 labels per column, so keep text a bit smaller

p <- ggplot(plot_tab, aes(x = ova_CPM, y = emb_CPM)) +
  # Regression lines first so points sit on top of them
  geom_smooth(method = "lm", aes(color = color_label, fill = fill_label)) +
  geom_point(size = 2, alpha = 0.8, aes(color = color_label)) +
  # Top 14 rings drawn last so they are visible on top of the other points
  geom_point(data = target_TEs_plot_tab,
             aes(color = "cyan"), shape = 1, size = 2.5, stroke = 1.2) +
  
  scale_color_identity(guide = "legend",
                       name = NULL,
                       breaks = c("blue", "red", "cyan"),
                       labels = c("nos-Gal4", "piwi KD", "piwi KD st4 H3K9me3+ TEs")) +
  scale_fill_identity(guide = "none") +
  guides(color = guide_legend(override.aes = list(
    shape = c(16, 16, 1),    # solid dot for genotypes, empty circle for the top 14
    size = c(2, 2, 4),
    linetype = c(1, 1, 0)    # no regression line in the cyan key
  ))) +
  
  # nos-Gal4 labels: a tidy right-aligned column in the empty upper-left area
  geom_text_repel(data = target_TEs_plot_tab[genotype == "nos"],
                  aes(label = TE, colour = color_label),
                  xlim = c(NA, 8.5), ylim = c(8.5, y_lim[2]),
                  direction = "y", hjust = 1,
                  fontface = "bold", size = label_size, show.legend = FALSE,
                  min.segment.length = 0, box.padding = 0.15,
                  segment.size = 0.25, segment.alpha = 0.6, max.overlaps = Inf) +
  
  # piwi KD labels: a tidy left-aligned column in the empty lower-right area
  geom_text_repel(data = target_TEs_plot_tab[genotype == "piwi"],
                  aes(label = TE, colour = color_label),
                  xlim = c(17.5, NA), ylim = c(3, 16.5),
                  direction = "y", hjust = 0,
                  fontface = "bold", size = label_size, show.legend = FALSE,
                  min.segment.length = 0, box.padding = 0.15,
                  segment.size = 0.25, segment.alpha = 0.6, max.overlaps = Inf) +
  
  scale_x_continuous(breaks = seq(0, 20, 5)) +
  coord_cartesian(xlim = x_lim, ylim = y_lim, clip = "off") +
  ylab("Embryo piRNA\n(log2 Norm. Counts)") + xlab("Ovaries piRNA\n(log2 Norm. Counts)") +
  theme_classic() +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        legend.position = "inside",
        legend.position.inside = c(0.68, 0.1),   # older ggplot2 (< 3.5): use legend.position = c(0.68, 0.1) instead
        legend.key.size = unit(.6, "cm"),
        legend.text = element_text(size = 12))
p

ggsave(file.path(out_dir, out_file),
       plot = p,
       device = "pdf",
       width = 7, height = 6, units = "in")