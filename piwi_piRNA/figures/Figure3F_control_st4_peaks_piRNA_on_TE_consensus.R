# Organized from: raw/scripts/make_plots/piwipaper_Figure3FG_peaks_over_TEcon.R
# Figure3F: insertions aligned to their TE consensus with overlapping stage 4 peaks and sense/antisense piRNA coverage, driver controls (control master stage 4 peaks)
# Input:  ../../reference/tables/<peaks>_narrow_peaks_overlap_mapped_TEcon_peaks.tsv (ChIP 14b); pirna_CPM_TEcon_table_{plus,minus}_1bp_avg.txt (small RNA 11b)
#         ../../reference/annotations/dmel-all-chromosome-r6.61_rm_parsed.bed (setup 12), TEcon_transposon_sequence_set_renamed.gff (setup 09), dmel_TE_list_table.txt (setup 04)
# Organized from the combined 3F-G script (split per figure)
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ggplot2)
library(patchwork)

### Directories ###
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"
out_dir <- "../plots/"



# Ensure output directory exists before saving
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

peak_genotypes <- c("control_master_emb_st4_H3K9me3")
peak_geno_labels <- c("Control Stage 4 H3K9me3")
figure_label <- c("Figure3F")

for (i in seq_along(peak_genotypes)) {
  peak_geno <- peak_genotypes[i]
  peak_geno_label <- peak_geno_labels[i]
  figure <- figure_label[i]
  
  
  ### Files ###
  TE_list_file <- "dmel_TE_list_table.txt"
  TEcon_mapped_file <- paste0(peak_geno,"_narrow_peaks_overlap_mapped_TEcon_peaks.tsv")
  RM_bed_file <- "dmel-all-chromosome-r6.61_rm_parsed.bed"
  GFF_file <- "TEcon_transposon_sequence_set_renamed.gff"
  pirna_plus_file <- "pirna_CPM_TEcon_table_plus_1bp_avg.txt"
  pirna_minus_file <- "pirna_CPM_TEcon_table_minus_1bp_avg.txt"
  
  ### Open Files ###
  TE_list_tab <- fread(file.path(anno_dir, TE_list_file))
  TEcon_mapped_tab <- fread(file.path(tables_dir, TEcon_mapped_file))
  pirna_plus_tab <- fread(file.path(tables_dir, pirna_plus_file))
  pirna_minus_tab <- fread(file.path(tables_dir, pirna_minus_file))
  
  rm_tab <- fread(
    file.path(anno_dir, RM_bed_file),
    col.names = c("te_chr", "te_start", "te_end", "te_name", "te_family", "te_strand", "c_start", "c_end", "c_left")
  )
  rm_tab[, c("c_start", "c_end", "c_left") := lapply(.SD, as.numeric), .SDcols = c("c_start", "c_end", "c_left")]
  
  # ------------------------------------------------------------------------------
  # 1. PARSE AND CLEAN THE GFF FOR ANNOTATIONS
  # ------------------------------------------------------------------------------
  gff_tab <- fread(cmd = paste0('grep -v "^#" ', file.path(anno_dir, GFF_file)), 
                   col.names = c("seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"))
  
  gff_sub <- gff_tab[!grepl("ID=", attributes)]
  gff_sub[, feat_name := sub(".*name=([^;]+).*", "\\1", attributes)]
  gff_sub[feat_name == attributes, feat_name := type]
  gff_sub[, feat_name := sub(".*\\\\", "", feat_name)]
  
  # CLEANUP: Rename LTRs in the feat_name column
  gff_sub[feat_name == "five_prime_LTR", feat_name := "5' LTR"]
  gff_sub[feat_name == "three_prime_LTR", feat_name := "3' LTR"]
  
  # ------------------------------------------------------------------------------
  # 2. MATCH PEAK GENOTYPE TO PIRNA GENOTYPE
  # ------------------------------------------------------------------------------
  # We assume "control" maps to "nos_emb_unfer" and "piwi" maps to "piwi_emb_unfer"
  pirna_base_geno <- ifelse(grepl("piwi", peak_geno), "piwi", "nos")
  pirna_col <- paste0(pirna_base_geno, "_emb_unfer")
  
  # ------------------------------------------------------------------------------
  # 3. DEFINE YOUR TARGET TEs & PREP
  # ------------------------------------------------------------------------------
  target_tes <- c("roo", "F-element", "Doc", "R1A1-element", "HMS-Beagle", "3S18")
  plot_list <- list()
  
  # ------------------------------------------------------------------------------
  # 4. LOOP AND GENERATE PLOTS
  # ------------------------------------------------------------------------------
  for (target_te in target_tes) {
    
    loci_bg <- rm_tab[te_name == target_te]
    if (nrow(loci_bg) == 0) {
      message(paste("Skipping", target_te, "- TE does not exist in the genome annotation."))
      next
    }
    
    plot_dt <- TEcon_mapped_tab[te_name == target_te]
    anno_dt <- gff_sub[seqid == target_te] 
    
    true_consensus_length <- TE_list_tab[TE == target_te, Length][1]
    te_class <- TE_list_tab[TE == target_te, Class][1]
    
    loci_bg[, locus_id := paste0(te_chr, ":", te_start, "-", te_end)]
    loci_bg[, fragment_length := c_end - c_start]
    setorder(loci_bg, -fragment_length, c_start)
    n_loci <- nrow(loci_bg)
    ordered_levels <- rev(unique(loci_bg$locus_id))
    loci_bg[, locus_id := factor(locus_id, levels = ordered_levels)]
    
    # ----------------------------------------------------------------------------
    # PLOT 1: THE ANNOTATION TRACK (Top)
    # ----------------------------------------------------------------------------
    if (nrow(anno_dt) > 0) {
      p_anno <- ggplot() +
        geom_segment(
          data = anno_dt,
          aes(x = start, xend = end, y = 1, yend = 1, color = feat_name),
          linewidth = 12 
        ) +
        geom_text(
          data = anno_dt,
          aes(x = (start + end) / 2, y = 1, label = feat_name),
          vjust = 0.5, size = 2.5, fontface = "bold", color = "black" 
        ) +
        scale_x_continuous(limits = c(0, true_consensus_length), expand = c(0, 0)) +
        scale_y_continuous(limits = c(0.5, 1.5), expand = c(0, 0)) +
        theme_classic() +
        theme(
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          axis.title = element_blank(),
          axis.line = element_blank(),
          legend.position = "none", 
          panel.grid.major.x = element_line(color = "grey95"),
          plot.margin = margin(t = 5.5, r = 5.5, b = 0, l = 5.5, unit = "pt")
        ) +
        labs(
          title = paste0(target_te," | ", "Consensus: ", true_consensus_length, " bp | Insertions: ", n_loci)
        )
    }
    
    # ----------------------------------------------------------------------------
    # PLOT 2: THE MAIN INSERTIONS PLOT (Middle)
    # ----------------------------------------------------------------------------
    p_main <- ggplot() +
      geom_segment(
        data = loci_bg, 
        aes(x = c_start, xend = c_end, y = locus_id, yend = locus_id),
        color = "grey85", 
        linewidth = 1.5
      )
    
    if (nrow(plot_dt) > 0) {
      plot_dt[, locus_id := paste0(te_chr, ":", te_start, "-", te_end)]
      plot_dt[, locus_id := factor(locus_id, levels = ordered_levels)]
      
      p_main <- p_main + geom_segment(
        data = plot_dt, 
        aes(x = mapped_consensus_start, xend = mapped_consensus_end, 
            y = locus_id, yend = locus_id),
        color = "purple4", 
        linewidth = 1.5
      )
    }
    
    p_main <- p_main +
      scale_x_continuous(limits = c(0, true_consensus_length), expand = c(0, 0)) +
      theme_classic() +
      theme(
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        # Remove x-axis text/lines so it flows seamlessly into the piRNA plot
        axis.text.x = element_blank(), 
        axis.ticks.x = element_blank(),
        axis.line.x = element_blank(),
        panel.grid.major.x = element_line(color = "grey95"),
        plot.margin = margin(t = 0, r = 5.5, b = 0, l = 5.5, unit = "pt")
      ) +
      labs(y = "Genomic\nInsertions", x = NULL)
    
    # ----------------------------------------------------------------------------
    # PLOT 3: piRNA COUNTS (Bottom)
    # ----------------------------------------------------------------------------
    # Subset piRNA data for the current TE and target columns
    pirna_cols <- c("TE", "Position", pirna_col)
    
    pi_plus <- pirna_plus_tab[TE == target_te, ..pirna_cols]
    colnames(pi_plus) <- c("TE", "Position", "pirna_plus")
    
    pi_minus <- pirna_minus_tab[TE == target_te, ..pirna_cols]
    colnames(pi_minus) <- c("TE", "Position", "pirna_minus")
    
    pi_merged <- merge(pi_plus, pi_minus, by = c("TE", "Position"), all = TRUE)
    
    max_y <- max(2^pi_merged$pirna_plus, na.rm = TRUE) 
    min_y <- min(-(2^pi_merged$pirna_minus), na.rm = TRUE)
    
    max_y_axis <- ifelse(max_y > 700, max_y, 700)
    min_y_axis <- ifelse(min_y < -700, min_y, -700)
    
    # 2. Set dynamic positions (e.g., 85% of the way to the maximum/minimum)
    y_pos_sense <- max_y_axis * 1.05
    y_pos_anti <- min_y_axis * 1.05
    
    p_pirna <- ggplot(pi_merged) +
      geom_col(aes(x = Position, y = 2^pirna_plus), fill = "red", width = 1) +
      geom_col(aes(x = Position, y = -(2^pirna_minus)), fill = "blue", width = 1) +
      geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
      scale_x_continuous(limits = c(0, true_consensus_length), expand = c(0, 0)) +
      scale_y_continuous(position = "right", limits = c(min_y_axis * 1.2, max_y_axis * 1.2),
                         name = NULL, # Remove title from right
                         sec.axis = sec_axis(~., name = "Emb. piRNA\n(Norm. Counts)")) +
      labs(x = "Consensus Coordinate (bp)") +
      theme_classic() +
      annotate("text", x = true_consensus_length * 0.02, y = y_pos_sense, label = "Sense", hjust = 0) +
      annotate("text", x = true_consensus_length * 0.02, y = y_pos_anti, label = "Anti-sense", hjust = 0) +
      theme(
        panel.grid.major.x = element_line(color = "grey95"),
        plot.margin = margin(t = 0, r = 5.5, b = 5.5, l = 5.5, unit = "pt"),
        axis.text.y.left = element_blank(),
        axis.ticks.y.left = element_blank(),
        axis.line.y.left = element_blank()
      )
    
    # ----------------------------------------------------------------------------
    # STACK PLOTS
    # ----------------------------------------------------------------------------
    if (nrow(anno_dt) > 0) {
      # Stack all 3 plots using patchwork
      p_combined <- p_anno / p_main / p_pirna + plot_layout(heights = c(0.6, 4, 3))
    } else {
      # Fallback if no annotation exists
      p_main <- p_main + labs(title = paste0(peak_geno_label, " peaks over ", target_te, " (", te_class, ")"))
      p_combined <- p_main / p_pirna + plot_layout(heights = c(12, 3))
    }
    
    plot_list[[target_te]] <- p_combined
    message(paste("Successfully processed:", target_te))
  }
  
  # ------------------------------------------------------------------------------
  # 5. COMBINE AND SAVE TO ONE PAGE
  # ------------------------------------------------------------------------------
  if (length(plot_list) > 0) {
    final_plot <- wrap_plots(plot_list, ncol = 1) +
      plot_annotation(
        title = paste0(peak_geno_label, " Peaks"),
        theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
      )
    
    # Slightly increased height modifier to accommodate the new piRNA panels
    dynamic_height <- length(plot_list) * 3 
    out_plot_file <- file.path(out_dir, paste0(figure, "_", peak_geno, "_pirna_over_TEcon.png"))
    
    ggsave(out_plot_file, device = png, plot = final_plot, 
           width = 6, height = dynamic_height, dpi = 300, units = "in",
           limitsize = FALSE
            )
    message(paste("All plots combined onto one page and saved to:", out_plot_file))
  } else {
    message("No plots were generated. Check your target_tes list.")
  }
}
