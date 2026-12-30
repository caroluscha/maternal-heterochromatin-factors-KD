# Organized from: raw/scripts/make_plots/piwipaper_Figure3CDE_combined_pirna_plots.R (split per figure)
# Figure S16: piRNA log2FC (left) and piRNA abundance (right) for the piwi KD stage 4 H3K9me3+ TE families vs the rest,
# ovaries (top) and unfertilized eggs (bottom); black bars = medians; one-sided permutation tests (10,000 random sets)
# Input:  ../../reference/tables/nos_piwi_<tissue>_diff_express_piRNA.txt (small RNA 12); piwi_project_TE_data_master_table.txt (integrative 01)
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir    <- "../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
diff_express_files <- list.files(path = tables_dir, pattern = "_diff_express_piRNA.txt")
TE_master_file <- "piwi_project_TE_data_master_table.txt"
out_file       <- "FigureS16_piRNA_FC_abundance_peak_rich_TEs_strips.pdf"

### Open files ###
TE_master_tab <- fread(file.path(tables_dir, TE_master_file))

### Define variables ###
stages_all    <- c("ova", "emb_unfer")
stages_labels <- c("Ovaries", "Embryos")
min_baseMean  <- 50      # drop low-abundance piRNA TEs; their fold changes are mostly noise
n_perm        <- 10000
peak_frac     <- 0.9     # highlighted TEs = smallest set capturing 90% of piwi KD stage 4 TE peaks
peak_col      <- "piwi_emb_st4_H3K9me3_narrow_peaks"
group_label   <- "piwi KD st4\nH3K9me3+ TEs"   # strip plot x-axis label

# piRNA abundance columns in the master table are <prefix>_<stage>_pirna
geno_prefix <- c("nos-Gal4" = "nos", "piwi KD" = "piwi")
geno_cols   <- c("nos-Gal4" = "blue3", "piwi KD" = "red3")
x_off       <- c("nos-Gal4" = -0.18, "piwi KD" = 0.18)   # side-by-side offset in the abundance strip plot

fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))

plot_theme <- theme_classic() +
  theme(axis.title  = element_text(size = 18),
        axis.text   = element_text(size = 15),
        legend.text = element_text(size = 14))

### Highlighted TEs: smallest set capturing `frac` of the piwi KD stage 4 peaks ###
top_TEs_for <- function(col, frac) {
  x <- TE_master_tab[, .(TE, peaks = get(col))]
  x[is.na(peaks), peaks := 0]
  setorder(x, -peaks)
  n_keep <- which(cumsum(x$peaks) / sum(x$peaks) >= frac)[1]
  x$TE[seq_len(n_keep)]
}

target_TEs <- top_TEs_for(peak_col, peak_frac)
message("piwi KD st4 H3K9me3+ TEs (", length(target_TEs), "): ", paste(target_TEs, collapse = ", "))

peak_tab <- TE_master_tab[, .(TE)]
peak_tab[, peak_group := factor(ifelse(TE %in% target_TEs, group_label, "Other TEs"),
                                levels = c(group_label, "Other TEs"))]

### One-sided permutation test: is the median of the highlighted TEs higher than random sets? ###
perm_test <- function(vals, is_hl) {
  n_grp    <- sum(is_hl)
  obs_med  <- median(vals[is_hl])
  null_med <- replicate(n_perm, median(sample(vals, n_grp)))
  (sum(null_med >= obs_med) + 1) / (n_perm + 1)
}

### Load data for each stage ###
de_list <- list(); fc_list <- list(); abs_list <- list()
for (i in seq_along(stages_all)) {
  stge <- stages_all[i]
  diff_express_file <- grep(x = diff_express_files, pattern = stge, value = T)
  de_tab <- fread(file.path(tables_dir, diff_express_file))
  de_list[[i]] <- de_tab
  
  # piRNA log2FC (> 0 = higher in piwi KD)
  fc_tab <- merge(de_tab[, .(TE = Geneid, log2FoldChange, baseMean)], peak_tab, by = "TE")
  fc_tab <- fc_tab[!is.na(log2FoldChange) & baseMean >= min_baseMean]
  fc_tab[, stage := stages_labels[i]]
  fc_list[[i]] <- fc_tab
  
  # Absolute piRNA levels, long format (one row per TE x genotype), same TE filter
  keep_TEs   <- de_tab[!is.na(log2FoldChange) & baseMean >= min_baseMean, Geneid]
  pirna_cols <- paste0(geno_prefix, "_", stge, "_pirna")
  abs_tab <- TE_master_tab[TE %in% keep_TEs, c("TE", pirna_cols), with = FALSE]
  setnames(abs_tab, pirna_cols, names(geno_prefix))
  abs_tab <- melt(abs_tab, id.vars = "TE", variable.name = "genotype", value.name = "pirna")
  abs_tab <- abs_tab[!is.na(pirna)]
  abs_tab[, genotype := factor(genotype, levels = names(geno_prefix))]
  abs_tab[, log_pirna := log2(pirna + 1)]   # +1 pseudocount so zero counts stay finite
  abs_tab <- merge(abs_tab, peak_tab, by = "TE")
  abs_tab[, stage := stages_labels[i]]
  abs_list[[i]] <- abs_tab
}

### Permutation tests (seeded in the same order as the original scripts) ###
set.seed(1)
fc_stats <- rbindlist(lapply(seq_along(stages_labels), function(i) {
  d  <- fc_list[[i]]
  hl <- d$peak_group != "Other TEs"
  data.table(test = "log2FC", stage = stages_labels[i], genotype = NA_character_,
             n_highlight = sum(hl), n_all = nrow(d),
             obs_med = median(d$log2FoldChange[hl]),
             perm_p = perm_test(d$log2FoldChange, hl))
}))

set.seed(1)
abs_stats <- rbindlist(lapply(seq_along(stages_labels), function(i) {
  rbindlist(lapply(names(geno_prefix), function(g) {
    d  <- abs_list[[i]][genotype == g]
    hl <- d$peak_group != "Other TEs"
    data.table(test = "abundance", stage = stages_labels[i], genotype = g,
               n_highlight = sum(hl), n_all = nrow(d),
               obs_med = median(d$log_pirna[hl]),
               perm_p = perm_test(d$log_pirna, hl))
  }))
}))

# Shared y-limits across stages; extra room at the bottom for the p-value text
fc_range  <- range(rbindlist(fc_list)$log2FoldChange)
abs_range <- range(rbindlist(abs_list)$log_pirna)
fc_ylim   <- fc_range  + c(-0.15, 0.05) * diff(fc_range)
abs_ylim  <- abs_range + c(-0.25, 0.05) * diff(abs_range)

### Plot 2: strip plot of piRNA log2FC, highlighted vs other TEs ###
make_fc_strip <- function(i) {
  d  <- fc_list[[i]]
  st <- fc_stats[stage == stages_labels[i]]
  hl <- d[peak_group != "Other TEs"]
  
  ggplot(d, aes(x = peak_group, y = log2FoldChange)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_jitter(data = d[peak_group == "Other TEs"],
                width = 0.2, height = 0, size = 1.8, alpha = 0.6, colour = "grey50") +
    geom_point(data = hl, size = 2.5, shape = 21, fill = "cyan", colour = "black", stroke = 0.6) +
    stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.4, colour = "black") +
    geom_text_repel(data = hl, aes(label = TE),
                    nudge_x = 0.35, direction = "y", hjust = 0, size = 3, fontface = "bold",
                    min.segment.length = 0, segment.size = 0.3, max.overlaps = Inf) +
    annotate("text", x = -Inf, y = fc_ylim[1], label = paste0("perm. p = ", fmt_p(st$perm_p)),
             hjust = -0.05, vjust = 0, size = 4.5) +
    scale_x_discrete(drop = FALSE) +
    coord_cartesian(ylim = fc_ylim) +
    labs(x = NULL, y = "piRNA log2 Fold Change\n(piwi KD / nos-Gal4)") +
    plot_theme
}

### Plot 3: strip plot of piRNA abundance, nos-Gal4 and piwi KD side by side ###
make_abund_strip <- function(i) {
  d  <- copy(abs_list[[i]])
  st <- abs_stats[stage == stages_labels[i]]
  y_step <- 0.09 * diff(abs_ylim)
  
  d[, xpos := as.integer(peak_group) + x_off[as.character(genotype)]]
  d[peak_group == "Other TEs", xpos := xpos + runif(.N, -0.08, 0.08)]
  hl  <- d[peak_group != "Other TEs"]
  med <- d[, .(m = median(log_pirna)), by = .(peak_group, genotype)]
  med[, xpos := as.integer(peak_group) + x_off[as.character(genotype)]]
  lb  <- hl[genotype == "piwi KD"]   # labels to the right of the KD points
  
  ggplot(d, aes(x = xpos, y = log_pirna, colour = genotype)) +
    geom_point(data = d[peak_group == "Other TEs"], size = 1.8, alpha = 0.5) +
    geom_line(data = hl, aes(group = TE), colour = "grey40", linewidth = 0.4) +
    geom_point(data = hl, aes(fill = genotype),
               shape = 21, colour = "black", size = 2.5, stroke = 0.6) +
    geom_segment(data = med, aes(x = xpos - 0.12, xend = xpos + 0.12, y = m, yend = m),
                 colour = "black", linewidth = 1) +
    geom_text_repel(data = lb, aes(label = TE), colour = "black",
                    nudge_x = 0.3, direction = "y", hjust = 0, size = 3, fontface = "bold",
                    min.segment.length = 0, segment.size = 0.3, max.overlaps = Inf) +
    annotate("text", x = 0.55, y = abs_ylim[1] + y_step,
             label = paste0("nos-Gal4: perm. p = ", fmt_p(st[genotype == "nos-Gal4", perm_p])),
             colour = geno_cols[["nos-Gal4"]], hjust = 0, vjust = 0, size = 4.5) +
    annotate("text", x = 0.55, y = abs_ylim[1],
             label = paste0("piwi KD: perm. p = ", fmt_p(st[genotype == "piwi KD", perm_p])),
             colour = geno_cols[["piwi KD"]], hjust = 0, vjust = 0, size = 4.5) +
    scale_x_continuous(breaks = 1:2, labels = levels(d$peak_group)) +
    scale_colour_manual(values = geno_cols, name = NULL) +
    scale_fill_manual(values = geno_cols, name = NULL) +
    coord_cartesian(xlim = c(0.5, 2.5), ylim = abs_ylim) +
    labs(x = NULL, y = "piRNA Abundance\nlog2(Norm. Counts)") +
    plot_theme +
    theme(legend.position = "bottom")
}

### Build panels: rows = ovaries, eggs; columns = log2FC strip, abundance strip ###
set.seed(2)   # jitter positions
title_theme <- theme(plot.title = element_text(size = 18, face = "italic", hjust = 0))
panels <- lapply(seq_along(stages_labels), function(i)
  list(make_fc_strip(i) + ggtitle(stages_labels[i]) + title_theme, make_abund_strip(i)))

s16_plot <- wrap_plots(c(panels[[1]], panels[[2]]), nrow = 2)

ggsave(file.path(out_dir, out_file), plot = s16_plot, device = cairo_pdf,
       width = 10, height = 10, units = "in")

### Stats summary ###
print(rbind(fc_stats, abs_stats))
