# Organized from: raw/scripts/make_plots/piwipaper_Figure4D_nos_piwi_diff_express_gene_emb_stages_box.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(dplyr)
library(ggplot2)

### Directories ###
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
diff_express_files <- list.files(path = tables_dir, pattern = "_diff_express_all_star.txt") %>%
  grep(pattern = "sRNA", invert = T, value = T)
TE_list_file <- "dmel_TE_list_table.txt"
early_st4_up_genes_list_file <- "st4_ZGA_minor_upregulated_early_genes.txt"
late_st4_up_genes_list_file <- "st4_ZGA_minor_upregulated_late_genes.txt"
st5_up_genes_list_file <- "st5_ZGA_major_upregulated_genes.txt"
maternal_decay_gene_list_file <- "maternal_decay_only_gene_list.txt"

### Open files ###
TE_list <- fread(file.path(anno_dir, TE_list_file))$TE
early_st4_up_genes_list <- fread(file.path(tables_dir, early_st4_up_genes_list_file))[[1]]
late_st4_up_genes_list <- fread(file.path(tables_dir, late_st4_up_genes_list_file))[[1]]
st5_up_genes_list <- fread(file.path(tables_dir, st5_up_genes_list_file))[[1]]
maternal_decay_gene_list <- fread(file.path(tables_dir, maternal_decay_gene_list_file))[[1]]

### Gene sets (early + late st4 merged into ZGA minor) ###
gene_sets <- list(
  "ZGA minor"      = unique(c(early_st4_up_genes_list, late_st4_up_genes_list)),
  "ZGA major"      = st5_up_genes_list,
  "Maternal Decay" = maternal_decay_gene_list,
  "TE"             = TE_list
)
set_levels <- names(gene_sets)

### Define variables ###
stages_all1 <- c("emb_st2_3", "emb_st4E", "emb_st2_3")
stages_all2 <- c("emb_st4E",  "emb_st4L", "emb_st4L")
stages_labels <- c("Stage 2/3 to 4E", "Stage 4E to 4L", "Stage 2/3 to 4L")
show_points <- TRUE   # set FALSE for boxes only

long_list <- list()
stat_list <- list()

for (i in seq_along(stages_all1)) {
  compare_stages <- paste0(stages_all1[i], "_vs_", stages_all2[i])
  stage_label <- stages_labels[i]
  
  nos_file  <- grep(compare_stages, diff_express_files, value = TRUE) %>% grep(pattern = "nos",  value = TRUE)
  piwi_file <- grep(compare_stages, diff_express_files, value = TRUE) %>% grep(pattern = "piwi", value = TRUE)
  
  nos_tab  <- fread(file.path(tables_dir, nos_file))[, .(Geneid, nos_foldchange = log2FoldChange)]
  piwi_tab <- fread(file.path(tables_dir, piwi_file))[, .(Geneid, piwi_foldchange = log2FoldChange)]
  gene_diff_express_tab <- merge(nos_tab, piwi_tab, by = "Geneid")
  
  # One row per gene per set
  set_tab <- rbindlist(lapply(set_levels, function(s)
    gene_diff_express_tab[Geneid %in% gene_sets[[s]]][, gene_set := s]))
  set_tab[, stage := stage_label]
  
  # Paired Wilcoxon (nos vs piwi KD, same genes) per gene set
  stat_list[[i]] <- set_tab[!is.na(nos_foldchange) & !is.na(piwi_foldchange),
                            .(n = .N,
                              p = if (.N >= 3) wilcox.test(nos_foldchange, piwi_foldchange,
                                                           paired = TRUE)$p.value else NA_real_),
                            by = .(gene_set, stage)]
  
  long_list[[i]] <- melt(set_tab, id.vars = c("Geneid", "gene_set", "stage"),
                         measure.vars = c("nos_foldchange", "piwi_foldchange"),
                         variable.name = "genotype", value.name = "log2FC")
}

long_tab <- rbindlist(long_list)[!is.na(log2FC)]
long_tab[, genotype := factor(genotype, levels = c("nos_foldchange", "piwi_foldchange"),
                              labels = c("nos-Gal4", "piwi KD"))]
long_tab[, gene_set := factor(gene_set, levels = set_levels)]
long_tab[, stage := factor(stage, levels = stages_labels)]

stat_tab <- rbindlist(stat_list)
stat_tab[, p_adj := p.adjust(p, method = "BH")]
stat_tab[, sig := fcase(is.na(p_adj), "",
                        p_adj < 0.001, "***",
                        p_adj < 0.01,  "**",
                        p_adj < 0.05,  "*",
                        default = "n.s.")]
stat_tab[, label := paste0(sig, "\nn=", n)]
stat_tab[, gene_set := factor(gene_set, levels = set_levels)]
stat_tab[, stage := factor(stage, levels = stages_labels)]

# y limits: cap so a few extreme genes don't squash the boxes (stats are unaffected)
lim <- min(max(abs(long_tab$log2FC)), 15)

p <- ggplot(long_tab, aes(x = gene_set, y = log2FC, fill = genotype)) +
  geom_hline(yintercept = 0, colour = "grey70", linetype = "dashed") +
  geom_boxplot(outlier.shape = if (show_points) NA else 19, outlier.size = 0.8,
               width = 0.7, position = position_dodge(width = 0.8))

if (show_points) {
  p <- p + geom_point(aes(colour = genotype),
                      position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8),
                      size = 0.6, alpha = 0.3, show.legend = FALSE)
}

p <- p +
  geom_boxplot(outlier.shape = NA, width = 0.7, alpha = 0.6,
               position = position_dodge(width = 0.8)) +   # redraw boxes over points
  geom_text(data = stat_tab, aes(x = gene_set, y = lim * 1.05, label = label),
            inherit.aes = FALSE, size = 4, lineheight = 0.9) +
  scale_fill_manual(name = "Genotype",
                    values = c("nos-Gal4" = "steelblue2", "piwi KD" = "firebrick2")) +
  scale_colour_manual(values = c("nos-Gal4" = "steelblue4", "piwi KD" = "firebrick4")) +
  facet_wrap(~ stage, nrow = 1) +
  coord_cartesian(ylim = c(-8, lim * 1.15)) +
  labs(x = NULL, y = "log2 Fold Change") +
  theme_classic() +
  theme(axis.title   = element_text(size = 18),
        axis.text    = element_text(size = 14),
        axis.text.x  = element_text(angle = 30, hjust = 1),
        strip.text   = element_text(size = 16, face = "italic"),
        strip.background = element_blank(),
        panel.spacing = unit(1.2, "lines"),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
        legend.title = element_blank(),
        legend.text  = element_text(size = 14),
        legend.position = "bottom", 
        legend.direction = "horizontal")


ggsave(file.path(out_dir, "Figure4D_nos_vs_piwi_emb_stages_geneset_boxplot.pdf"),
       plot = p, device = "pdf", width = 15, height = 5.5, units = "in")
