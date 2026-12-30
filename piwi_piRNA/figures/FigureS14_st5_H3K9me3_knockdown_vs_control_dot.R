# Figure S14: stage-5 H3K9me3 in piwi knockdown vs driver-control embryos, per TE family
# Input:  ../../reference/tables/piwi_project_TE_data_master_table.txt (integrative 01)
# Output: ../plots/FigureS14_st5_H3K9me3_knockdown_vs_control_dot.pdf
# Highlighted (cyan): TE families with higher egg piRNA abundance in piwi KD than in controls
library(data.table)
library(ggplot2)
library(ggrepel)

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = F)

### Files ###
TE_master_file <- "piwi_project_TE_data_master_table.txt"
out_file <- "FigureS14_st5_H3K9me3_knockdown_vs_control_dot.pdf"

### Open Files ###
TE_master_tab <- fread(file.path(tables_dir, TE_master_file))

### Stage 5 H3K9me3 enrichment (log2) and egg piRNA change per TE ###
TE_enrich_tab <- TE_master_tab[, .(TE,
                                   nos_emb_st5_H3K9me3, piwi_emb_st5_H3K9me3,
                                   nos_emb_unfer_pirna, piwi_emb_unfer_pirna)]
TE_enrich_tab <- TE_enrich_tab[!is.na(nos_emb_st5_H3K9me3) & !is.na(piwi_emb_st5_H3K9me3)]
TE_enrich_tab[, pirna_up := !is.na(piwi_emb_unfer_pirna) & piwi_emb_unfer_pirna > nos_emb_unfer_pirna]
TE_enrich_tab[, lower_in_kd := piwi_emb_st5_H3K9me3 < nos_emb_st5_H3K9me3]

count_label <- paste0(
  sum(TE_enrich_tab$lower_in_kd), " of ", nrow(TE_enrich_tab), " TE families lower in piwi KD\n",
  sum(TE_enrich_tab[pirna_up == TRUE]$lower_in_kd), " of ", sum(TE_enrich_tab$pirna_up),
  " piRNA-up TE families lower in piwi KD")

### Same limits on both axes ###
ax_lim <- range(c(TE_enrich_tab$nos_emb_st5_H3K9me3, TE_enrich_tab$piwi_emb_st5_H3K9me3)) + c(-0.5, 0.5)

p <- ggplot(TE_enrich_tab, aes(x = nos_emb_st5_H3K9me3, y = piwi_emb_st5_H3K9me3)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey80") +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey80") +
  geom_point(data = TE_enrich_tab[pirna_up == FALSE], size = 2, alpha = 0.6, colour = "grey50") +
  geom_point(data = TE_enrich_tab[pirna_up == TRUE], aes(fill = "Higher egg piRNA in piwi KD"),
             size = 3, shape = 21, colour = "black", stroke = 0.6) +
  geom_text_repel(data = TE_enrich_tab[pirna_up == TRUE], aes(label = TE), size = 3.5, fontface = "bold",
                  min.segment.length = 0, segment.size = 0.3, max.overlaps = Inf, show.legend = FALSE) +
  annotate("text", x = ax_lim[1] + 0.5, y = ax_lim[2], label = count_label,
           hjust = 0, vjust = 1, size = 5, lineheight = 0.9) +
  scale_fill_manual(values = c("Higher egg piRNA in piwi KD" = "cyan"), name = NULL) +
  coord_fixed(xlim = ax_lim, ylim = ax_lim) +
  labs(x = "nos-Gal4 Stage 5 H3K9me3\nlog2(ChIP Enrichment)",
       y = "piwi KD Stage 5 H3K9me3\nlog2(ChIP Enrichment)") +
  theme_classic() +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        legend.position = "bottom",
        legend.text = element_text(size = 14))

ggsave(file.path(out_dir, out_file), plot = p, device = "pdf",
       width = 7, height = 7.8, units = "in")
