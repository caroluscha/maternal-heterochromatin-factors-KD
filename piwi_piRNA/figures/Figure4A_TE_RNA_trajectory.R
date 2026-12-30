# Organized from: raw/scripts/make_plots/piwipaper_Figure4A_TE_express_trajectory.R
# Figure 4A: TE RNA abundance (log2 TPM) in ovaries and staged embryos; heavy lines = family medians, bars = 1.5x IQR, thin lines = the 14 families from Fig 3A
# Input:  ../../reference/tables/nos_piwi_TE_TPM_TEgeno_gene_sum_norm_avg.txt (RNA-seq 06a)
# STATUS: reviewed (Dec 30, 2026)
# ==============================================================================
# LIBRARIES
# ==============================================================================
library(data.table)
library(ggplot2)

# ==============================================================================
# DIRECTORIES & FILES
# ==============================================================================
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"
out_dir <- "../plots/"

TPM_file <- "nos_piwi_TE_TPM_TEgeno_gene_sum_norm_avg.txt"   # values already log2 TPM
TE_list_file <- "dmel_TE_list_table.txt"

# ==============================================================================
# LOAD DATA
# ==============================================================================
TPM_tab <- fread(file.path(tables_dir, TPM_file))
setnames(TPM_tab, "Geneid", "TE")
TE_list_tab <- fread(file.path(anno_dir, TE_list_file))
TE_list <- TE_list_tab$TE

# ==============================================================================
# DEFINE VARIABLES
# ==============================================================================
# Same 14 TEs highlighted throughout Figure 3
target_TEs <- c("F-element", "Doc", "R1A1-element", "roo", "HMS-Beagle", "3S18",
                "Rt1b", "opus", "mdg3", "copia", "297", "GATE",
                "Stalker4", "baggins")

express_groups <- c("nos_ova", "nos_emb_st2_3", "nos_emb_st4E", "nos_emb_st4L", "nos_emb_st5E", "nos_emb_st5L",
                    "piwi_ova", "piwi_emb_st2_3", "piwi_emb_st4E", "piwi_emb_st4L")
stage_labels <- c("Ovaries", "Embryo St2/3", "Embryo St4 Early", "Embryo St4 Late", "Embryo St5 Early", "Embryo St5 Late",
                  "Ovaries", "Embryo St2/3", "Embryo St4 Early", "Embryo St4 Late")

sample_map <- data.table(Sample   = express_groups,
                         Genotype = factor(ifelse(grepl("^nos", express_groups), "nos-Gal4", "piwi KD"),
                                           levels = c("nos-Gal4", "piwi KD")),
                         Stage    = factor(stage_labels, levels = unique(stage_labels)))

plot_colors <- c("nos-Gal4" = "blue", "piwi KD" = "red")

base_theme <- theme_classic() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, color = "black"),
        axis.text.y = element_text(color = "black"),
        axis.title  = element_text(size = 18),
        axis.text   = element_text(size = 15),
        legend.text = element_text(size = 14),
        legend.key.size = unit(0.6, "cm"),
        legend.title = element_blank())

# ==============================================================================
# RESHAPE
# ==============================================================================
# data.table:: prefix so reshape2's melt/dcast (if loaded in the session) aren't used instead
long_data <- data.table::melt(TPM_tab[TE %in% TE_list, c("TE", express_groups), with = FALSE],
                              id.vars = "TE", variable.name = "Sample", value.name = "TPM")
long_data <- merge(long_data, sample_map, by = "Sample")
setDT(long_data)

# Panel 2 assumes these values are already log2 TPM (as the y-axis label says).
# If the table holds raw TPM instead, values will be large, so transform here.
if (max(long_data$TPM, na.rm = TRUE) > 50) {
  message("Values look like raw TPM, converting to log2(TPM + 1)")
  long_data[, TPM := log2(TPM + 1)]
}

# Median and 1.5x IQR range per genotype and stage (same whisker rule as geom_boxplot:
# the most extreme values within Q1 - 1.5*IQR and Q3 + 1.5*IQR)
whisker_lo <- function(x) { x <- x[!is.na(x)]; q <- quantile(x, c(0.25, 0.75)); min(x[x >= q[1] - 1.5 * diff(q)]) }
whisker_hi <- function(x) { x <- x[!is.na(x)]; q <- quantile(x, c(0.25, 0.75)); max(x[x <= q[2] + 1.5 * diff(q)]) }
summary_data <- long_data[, .(Median = median(TPM, na.rm = TRUE),
                              Lo = whisker_lo(TPM),
                              Hi = whisker_hi(TPM)),
                          by = .(Genotype, Stage)]

pd <- position_dodge(width = 0.4)

# ==============================================================================
# PANEL 1: TE expression trajectory (median + 1.5x IQR), the 14 TEs as thin lines
# ==============================================================================
p_traj <- ggplot() +
  # The 14 TEs: thin lines per TE
  geom_line(data = long_data[TE %in% target_TEs],
            aes(x = Stage, y = TPM, group = interaction(TE, Genotype), colour = Genotype),
            alpha = 0.25, linewidth = 0.4, position = pd) +
  # 1.5x IQR range as a thick bar
  geom_linerange(data = summary_data,
                 aes(x = Stage, ymin = Lo, ymax = Hi, colour = Genotype),
                 linewidth = 2, alpha = 0.5, position = pd) +
  geom_line(data = summary_data,
            aes(x = Stage, y = Median, group = Genotype, colour = Genotype),
            linewidth = 1, position = pd) +
  geom_point(data = summary_data,
             aes(x = Stage, y = Median, colour = Genotype, fill = Genotype),
             size = 2.5, shape = 21, stroke = 1, position = pd) +
  scale_colour_manual(values = plot_colors) +
  scale_fill_manual(values = plot_colors, guide = "none") +
  labs(x = NULL, y = "TE Expression Log2 TPM") +
  base_theme +
  theme(legend.position = "inside",
        legend.position.inside = c(0.95, 0.95),   # ggplot2 < 3.5: use legend.position = c(0.95, 0.95)
        legend.justification = c(1, 1))

ggsave(file.path(out_dir, "Figure4A_nos_piwi_TE_express_line.pdf"),
       plot = p_traj, device = "pdf", width = 6, height = 5, units = "in")
