# TE expression by embryo stage
# Organized from: raw/scripts/processing_data/TE_expression_by_stage.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)
library(ggplot2)
library(patchwork)
library(car)
library(visreg)
library(viridis)
library(scales)
library(broom)
library(lme4)
library(lmerTest)
library(emmeans)
library(interactions)
library(ggrepel)
library(rlang)

### Directories ###
tables_dir <- "../../reference/tables/"
enrich_dir <- "../../chip-seq/processed/enrich/featcounts/"
metadata_dir <- "../../reference/metadata/"
anno_dir <- "../../reference/annotations/"
out_dir <- "../../plots/FigureX/"
dir.create(out_dir, showWarnings = F)

### Files ###
TE_list_file <- "dmel_TE_list_table.txt"
master_table_file <- "piwi_project_TE_data_master_table.txt"
TE_express_foldchange_files <- list.files(tables_dir, "vs")

### Open Files ###
TE_list_tab <- fread(file.path(anno_dir ,TE_list_file))

master_table <- fread(file.path(tables_dir, master_table_file))

TE_list <- master_table$TE

### Define Variables ###
chip_groups <- c("nos_emb_st4_H3K9me3", "nos_emb_st5_H3K9me3",
                 "piwi_emb_st4_H3K9me3", "piwi_emb_st5_H3K9me3")
chip_stage <- c("st4", "st5")
chip_genoypes <- c("piwi", "nos")

express_groups <- c("nos_emb_st4E", "nos_emb_st4L", "nos_emb_st5E", "nos_emb_st5L",
                    "piwi_emb_st4E", "piwi_emb_st4L")
express_foldchange_groups <- c("emb_st2_3_vs_emb_st4E", "emb_st4E_vs_emb_st4L", "emb_st4L_vs_emb_st5E", "emb_st5E_vs_emb_st5L")

pirna_groups <- c("nos_emb_unfer", "nos_ova", "piwi_emb_unfer", "piwi_ova")

nos_stages1 <-  c("emb_st2_3","emb_st4E", "emb_st4L", "emb_st5E")
nos_stages2 <- c("emb_st4E","emb_st4L", "emb_st5E", "emb_st5L")

target_TEs <- c("Rt1b", "opus", "R1A1-element", "roo", "F-element", "Doc", "HMS-Beagle", "3S18")

#     Build Master Table
##################################

### Add ChIP enrichment to mastertable ###

long_master_table <- data.table(TE = c(TE_list, TE_list),
                                genotype = c(rep("nos", length.out = length(TE_list)), rep("piwi", length.out = length(TE_list))),
                                st4_chip = c(master_table$nos_emb_st4_H3K9me3, master_table$piwi_emb_st4_H3K9me3),
                                st5_chip = c(master_table$nos_emb_st5_H3K9me3, master_table$piwi_emb_st5_H3K9me3)
)

### Add ChIP peaks number to mastertable ###
long_master_table[, st4_peaks := c(master_table$control_master_emb_st4_H3K9me3_narrow_peaks, master_table$piwi_emb_st4_H3K9me3_narrow_peaks)][
  , st5_peaks := c(master_table$control_master_emb_st5_H3K9me3_narrow_peaks, master_table$piwi_emb_st5_H3K9me3_narrow_peaks)
]

### Add piRNA to mastertable ###
long_master_table[, ova_pirna := log2(c(master_table$nos_ova_pirna, master_table$piwi_ova_pirna))][
  , emb_pirna := log2(c(master_table$nos_emb_unfer_pirna, master_table$piwi_emb_unfer_pirna))
]

### Add TE expression to mastertable ###
long_master_table[, ova_express := c(master_table$nos_ova_express, master_table$piwi_ova_express)][
  ,st2_3_express := c(master_table$nos_emb_st2_3_express, master_table$piwi_emb_st2_3_express)
][
  ,st4E_express := c(master_table$nos_emb_st4E_express, master_table$piwi_emb_st4E_express)
][
  ,st4L_express := c(master_table$nos_emb_st4L_express, master_table$piwi_emb_st4L_express)
][
  ,st5E_express := c(master_table$nos_emb_st5E_express, rep(NA, length.out = length(TE_list)))
][
  ,st5L_express := c(master_table$nos_emb_st5L_express, rep(NA, length.out = length(TE_list)))
]

### Add TE expression to mastertable ###
long_master_table[,st2_3_express_copynorm := c(master_table$nos_emb_st2_3_express_copynorm, master_table$piwi_emb_st2_3_express_copynorm)
][
  ,st4E_express_copynorm := c(master_table$nos_emb_st4E_express_copynorm, master_table$piwi_emb_st4E_express_copynorm)
][
  ,st4L_express_copynorm := c(master_table$nos_emb_st4L_express_copynorm, master_table$piwi_emb_st4L_express_copynorm)
]

long_master_table$st4_peaks[is.na(long_master_table$st4_peaks)] <- 0
long_master_table$st5_peaks[is.na(long_master_table$st5_peaks)] <- 0

### Add TE expression fold change between stage2/3 and other stages to mastertable ###
i <- 1
for (i in seq_along(express_foldchange_groups)) {
  print(i)
  foldchange_group <- express_foldchange_groups[i]
  nos_TE_exp_fold_file <- grep(foldchange_group, TE_express_foldchange_files, value = T) %>%
    grep(pattern = "nos", value = T)
  nos_TE_fold_tab <- fread(file.path(tables_dir, nos_TE_exp_fold_file), select = c(1,3,7))[Geneid %in% TE_list]
  setnames(nos_TE_fold_tab, c("Geneid", "log2FoldChange", "padj"), c("TE", paste0(foldchange_group,"_express_foldchange"), paste0(foldchange_group,"_padj")))
  nos_TE_fold_tab[,genotype := "nos"]

  piwi_TE_exp_fold_file <- grep(foldchange_group, TE_express_foldchange_files, value = T) %>%
    grep(pattern = "piwi", value = T)
  if (length(piwi_TE_exp_fold_file) == 0) {
    piwi_colname <- paste0(foldchange_group,"_express_foldchange")
    piwi_TE_fold_tab <- data.table(TE = nos_TE_fold_tab$TE)
    piwi_TE_fold_tab[, (piwi_colname) := NA][, (paste0(foldchange_group,"_padj")) := NA][, genotype := "piwi"]

  } else {
    piwi_TE_fold_tab <- fread(file.path(tables_dir, nos_TE_exp_fold_file), select = c(1,3,7))[Geneid %in% TE_list]
    setnames(piwi_TE_fold_tab, c("Geneid", "log2FoldChange", "padj"), c("TE", paste0(foldchange_group,"_express_foldchange"), paste0(foldchange_group,"_padj")))
    piwi_TE_fold_tab[,genotype := "piwi"]
  }

  TE_fold_tab <- rbind(nos_TE_fold_tab, piwi_TE_fold_tab)

  long_master_table <- merge(long_master_table, TE_fold_tab, by = c("TE", "genotype"), all.x = T)

}

long_master_table[, `:=`(
  grp_mean = mean(emb_pirna, na.rm = TRUE),
  grp_sd = sd(emb_pirna, na.rm = TRUE)
), by = genotype]

long_master_table[, piRNA_Category := fcase(
  emb_pirna < (grp_mean - 0.5 * grp_sd), "Low",
  emb_pirna >= (grp_mean - 0.5 * grp_sd) & emb_pirna <= (grp_mean + 0.5 * grp_sd), "Mean",
  emb_pirna > (grp_mean + 0.5 * grp_sd), "High"
)]

### Add TE copynumber to mastertable ###
long_master_table[, TE_cov := log2(c(master_table$nos_TE_cov, master_table$piwi_TE_cov))]

df_nos <- long_master_table[long_master_table$genotype == "nos", ]

df_nos[, express_stage_bias := case_when(
  (emb_st2_3_vs_emb_st4E_padj <= 0.05 & emb_st2_3_vs_emb_st4E_express_foldchange >= 1) |
    (emb_st4E_vs_emb_st4L_padj <= 0.05 & emb_st4E_vs_emb_st4L_express_foldchange >= 1) ~ "Early bias",
  emb_st4L_vs_emb_st5E_padj <= 0.05 & emb_st4L_vs_emb_st5E_express_foldchange >= 1 ~ "MZT bias",
  emb_st5E_vs_emb_st5L_padj <= 0.05 & emb_st5E_vs_emb_st5L_express_foldchange >= 1 ~ "Late bias",
  T ~ "No bias"

)]

express_stages <- c("st2_3_express", "st4E_express", "st4L_express", "st5E_express", "st5L_express")
express_stage_labels <- c("Stage 2/3 Expression", "Stage 4 Early Expression", "Stage 4 Late Expression", "Stage 5 Early Expression", "Stage 5 Late Expression")
i <- 5
for (i in seq_along(express_stages)) {
  express_stage <- express_stages[i]
  express_stage_label <- express_stage_labels[i]

  express_p <- ggplot(df_nos, aes(x = express_stage_bias, y = !!sym(express_stage))) +
    geom_boxplot()+
    geom_point(aes(x = express_stage_bias, y = !!sym(express_stage)) )
  express_p
}

chip_stages <- c("st4_chip", "st5_chip")
chip_stage_labels <- c("Stage 4 Expression", "Stage 5")
i <- 2
for (i in seq_along(express_stages)) {
  chip_stage <- chip_stages[i]
  chip_stage_label <- chip_stage_labels[i]

  chip_p <- ggplot(df_nos, aes(x = express_stage_bias, y = !!sym(chip_stage))) +
    geom_boxplot()
  chip_p
}

chip_stages <- c("st4_chip", "st5_chip")
chip_stage_labels <- c("Stage 4 Expression", "Stage 5")
i <- 2
for (i in seq_along(express_stages)) {
  chip_stage <- chip_stages[i]
  chip_stage_label <- chip_stage_labels[i]

  pirna_p <- ggplot(df_nos, aes(x = express_stage_bias, y = emb_pirna)) +
    geom_boxplot()
  pirna_p
}

express_stages <- c("st2_3_express", "st4E_express", "st4L_express", "st5E_express", "st5L_express")
express_stage_labels <- c("Stage 2/3 Expression", "Stage 4 Early Expression", "Stage 4 Late Expression", "Stage 5 Early Expression", "Stage 5 Late Expression")
chip_stages <- c("st5_chip", "st4_chip", "st5_peaks", "st4_peaks")
chip_stage_labels <- c("Stage 5 H3K9me3 Enrichment", "Stage 4 H3K9me3 Enrichment", "# of Stage 5 H3K9me3 Peaks", "# of Stage 4 H3K9me3 Peaks")
nos_chip_lm_summary_file <- file.path(out_dir, "nos_chip_express_stage_model_summaries.txt")
j <- 1
for (j in seq_along(chip_stages)){
  plot_list_chip_lm <- list()
  chip_stage <- chip_stages[j]
  chip_stage_label <- chip_stage_labels[j]
  formula_str <- paste(chip_stage, "~ st2_3_express * emb_pirna + st4E_express * emb_pirna + st4L_express * emb_pirna + st5E_express * emb_pirna + st5L_express * emb_pirna")
  dynamic_formula <- as.formula(formula_str)
  nos_chip_model_lm <- lm(dynamic_formula, data = df_nos)
  summary(nos_chip_model_lm)

  cat(paste("\n\n========================================================\n"), file = nos_chip_lm_summary_file, append = TRUE)
  cat(paste("Model for:", chip_stage_label, "(", chip_stage, ")\n"), file = nos_chip_lm_summary_file, append = TRUE)
  cat(paste("Formula:", formula_str, "\n"), file = nos_chip_lm_summary_file, append = TRUE)
  cat(paste("========================================================\n\n"), file = nos_chip_lm_summary_file, append = TRUE)

  # 4. Append the actual summary output to the text file
  capture.output(summary(nos_chip_model_lm), file = nos_chip_lm_summary_file, append = TRUE)
  i <- 1
  for (i in seq_along(express_stages)) {
    express_stage <- express_stages[i]
    express_stage_label <- express_stage_labels[i]

    nos_chip_interact <- interact_plot(
      model = nos_chip_model_lm,
      pred = !!sym(express_stage),
      modx = express_stage_bias,
      modx.labels = c("Low", "Mean", "High"),
      colors =  c("#D55E00", "#009E73", "purple3"),
      plot.points = TRUE,
      point.alpha = 0.5,
      x.label = express_stage_label,
      y.label = chip_stage_label,
      legend.main = "Expression timing"
    ) +
      geom_text_repel(
        data = df_nos, # Swapped back to your full dataset
        aes(x = !!sym(express_stage), y = !!sym(chip_stage), label = TE), # Ensure TE_family is your actual column name
        size = 3.5,
        fontface = "italic",
        box.padding = 0.5,
        point.padding = 0.3,
        segment.color = "grey50",
        max.overlaps = 10,
        inherit.aes = FALSE
      )#+
    #xlim(-1, 13) +ylim(-4,6)
    final_plot_chip_lm_rows[[i]] <- nos_chip_interact
  }

  final_plot_chip_lm_rows <- wrap_plots(plot_list_chip_lm, nrow = 1) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  final_plot_chip_lm

}

ggsave(file.path(out_dir, paste0("FigureX_nos_express_timing_express_vs_", chip_stage, "_h3k9me3_regress.pdf")),
       plot = final_plot_chip_lm,
       device = "pdf",
       width = 15, height = 6, units = "in")

