# Organized from: raw/scripts/make_plots/piwipaper_Figure3A_piRNA_st4peaks_barV3.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ggplot2)
library(grid)
library(patchwork) 

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../plots/"

### Files ###
CPM_file <- "pirna_rel_abu_table_minus_avg.txt"
master_file <- "piwi_project_TE_data_master_table.txt"

out_file <- "Figure3A_nos_piwi_embst4st5_peaks_ova_emb_pirna_bar.pdf"

### Open Files ###
master_table <- fread(file.path(tables_dir, master_file))

### Select TEs: the smallest set that captures 90% of stage 4 TE peaks, in nos-Gal4 OR piwi KD ###
peak_frac <- 0.9
st4_cols <- c("control_master_emb_st4_H3K9me3_narrow_peaks", "piwi_emb_st4_H3K9me3_narrow_peaks")

top_TEs_for <- function(col, frac) {
  x <- master_table[, .(TE, peaks = get(col))]
  x[is.na(peaks), peaks := 0]
  setorder(x, -peaks)
  cum_frac <- cumsum(x$peaks) / sum(x$peaks)
  n_keep <- which(cum_frac >= frac)[1]        # first TE where the running total reaches 90%
  x$TE[seq_len(n_keep)]
}

TE_sets <- lapply(st4_cols, top_TEs_for, frac = peak_frac)
names(TE_sets) <- c("nos-Gal4", "piwi KD")
for (g in names(TE_sets)) message(g, " (", length(TE_sets[[g]]), " TEs): ", paste(TE_sets[[g]], collapse = ", "))

target_TEs <- union(TE_sets[[1]], TE_sets[[2]])
message("Union: ", length(target_TEs), " TEs")

# Keep the same row order as before: most piwi KD stage 4 peaks at the top
target_TE_table <- master_table[TE %in% target_TEs]
setorder(target_TE_table, -piwi_emb_st4_H3K9me3_narrow_peaks, na.last = T)

CPM_tab <- fread(file.path(tables_dir, CPM_file))[TE %in% target_TE_table$TE]
CPM_tab[,TE := factor(TE, levels = target_TE_table$TE)]
setorder(CPM_tab, TE)

### Build Plot Table ###
plot_table <- data.table(
  TE = c(target_TE_table$TE, target_TE_table$TE),
  genotype = c(rep("nos-Gal4", length.out = length(target_TE_table$TE)), 
               rep("piwi KD", length.out = length(target_TE_table$TE))),
  st4_peaks = c(target_TE_table$control_master_emb_st4_H3K9me3_narrow_peaks,
                target_TE_table$piwi_emb_st4_H3K9me3_narrow_peaks),
  st5_peaks = c(target_TE_table$control_master_emb_st5_H3K9me3_narrow_peaks,
                target_TE_table$piwi_emb_st5_H3K9me3_narrow_peaks),
  ova_antisense_pirna = 2^(c(CPM_tab$nos_ova, CPM_tab$piwi_ova)),
  emb_antisense_pirna = 2^(c(CPM_tab$nos_emb_unfer, CPM_tab$piwi_emb_unfer))
)

# Ensure TEs plot top-to-bottom
plot_table$TE <- factor(plot_table$TE, levels = rev(unique(plot_table$TE)))

### Define Shared Plot Aesthetics ###
my_base_theme <- theme_classic() +
  theme(
    axis.line.x = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    # Thick y-axis line on every panel so the panels are easy to tell apart
    axis.line.y = element_line(color = "black", linewidth = 0.6),
    # Angled X-axis labels
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 8),
    # Remove individual X-axis titles so we can add shared ones later
    axis.title.x = element_blank(),
    # Vertical grid lines aligned with ticks
    panel.grid.major.x = element_line(color = "gray85", linewidth = 0.5),
    # Title styling (acts as facet header)
    plot.title = element_text(size = 9, hjust = 0.5)
  )

# Function to alternate tick labels
alt_labels <- function(x) ifelse(seq_along(x) %% 2 == 0, "", x)

# Color mapping
genotype_colors <- c("nos-Gal4" = "blue", "piwi KD" = "red")


### Generate Individual Plots ###

# Plot 1: Stage 4 Peaks
p1 <- ggplot(plot_table, aes(x = st4_peaks, y = TE, fill = genotype)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.8) +
  scale_x_continuous(n.breaks = 6, labels = alt_labels, expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = genotype_colors) +
  my_base_theme +
  theme(axis.line.y = element_line(color = "black"),
        axis.text.y = element_text(color = "black", size = 10),
        axis.title.y = element_blank()) +
  labs(title = "Embryo\nStage 4\nPeaks")

# Plot 2: Stage 5 Peaks
p2 <- ggplot(plot_table, aes(x = st5_peaks, y = TE, fill = genotype)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.8) +
  scale_x_continuous(n.breaks = 6, labels = alt_labels, expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = genotype_colors) +
  my_base_theme +
  theme( axis.text.y = element_blank(), 
        axis.ticks.y = element_blank(), axis.title.y = element_blank()) +
  labs(title = "Embryo\nStage 5\nPeaks") 

# Plot 3: Ova Antisense
p3 <- ggplot(plot_table, aes(x = ova_antisense_pirna, y = TE, fill = genotype)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.8) +
  scale_x_continuous(n.breaks = 6, labels = alt_labels, expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = genotype_colors) +
  my_base_theme +
  theme( axis.text.y = element_blank(), 
        axis.ticks.y = element_blank(), axis.title.y = element_blank()) +
  labs(title = "Ovaries\nAntisense\npiRNA") 

# Plot 4: Emb Antisense
p4 <- ggplot(plot_table, aes(x = emb_antisense_pirna, y = TE, fill = genotype)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.8) +
  scale_x_continuous(n.breaks = 6, labels = alt_labels, expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = genotype_colors) +
  my_base_theme +
  theme( axis.text.y = element_blank(), 
        axis.ticks.y = element_blank(), axis.title.y = element_blank()) +
  labs(title = "Embryo\nAntisense\npiRNA") 


### Assemble Custom Layout and Save ###

# Create the shared text labels using grid
label_peaks <- textGrob("# of H3K9me3 Peaks", gp = gpar(fontsize = 10, col = "black"))
label_counts <- textGrob("Normalized Counts", gp = gpar(fontsize = 10, col = "black"))

# Define the patchwork layout matrix
# ABCD = the 4 plots in row 1
# EEFF = the 2 shared labels in row 2
layout_matrix <- "
  ABCD
  EEFF
"

# Stitch together, passing the labels through wrap_elements()
final_plot <- p1 + p2 + p3 + p4 + 
  wrap_elements(panel = label_peaks) + 
  wrap_elements(panel = label_counts) +
  plot_layout(design = layout_matrix, heights = c(1, 0.05), guides = "collect") & 
  theme(legend.position = "bottom", 
        legend.title = element_blank(),
        legend.text = element_text(size = 10),       # Increases the text size
        legend.key.size = unit(0.6, "cm"),
        plot.margin = margin(t = 1, r = 2, b = 1, l = 1, unit = "pt")
  )
# Print to viewer
print(final_plot)

# # Save Plot
ggsave(filename = file.path(out_dir, out_file), device = "pdf",
       plot = final_plot, width = 4, height = 6)

