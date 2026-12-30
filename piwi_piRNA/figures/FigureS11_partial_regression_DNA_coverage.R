# Figure S11: TE-family piRNA abundance and embryonic H3K9me3, adjusted for genomic DNA coverage
# Input:  ../../reference/tables/piwi_project_TE_data_master_table.txt (integrative 01)
# Output: ../plots/FigureS11_partial_regression_h3k9me3_vs_egg_piRNA_DNA_coverage.pdf
#         ../../reference/tables/FigureS11_h3k9me3_piRNA_DNA_coverage_regression_table.txt (not in the paper)
library(data.table)
library(ggplot2)
library(patchwork)

### Model ###
# H3K9me3 ~ egg piRNA + TE DNA content, fit separately for nos and piwi KD
# TE DNA content here: TE DNA coverage from embryo inputs (log2; nos_TE_cov / piwi_TE_cov, ChIP 15)
# H3K9me3: stage 4 and stage 5, enrichment (log2 ChIP/input) and number of peaks (log2 + 1)
# piRNA: abundance in unfertilized eggs (log2)
# Plots are partial regression (added-variable) plots:
#   x = egg piRNA residuals after regressing out TE DNA content
#   y = H3K9me3 residuals after regressing out TE DNA content
#   the slope equals the piRNA coefficient in H3K9me3 ~ piRNA + TE DNA content

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = F)

### Files ###
master_file <- "piwi_project_TE_data_master_table.txt"
out_file <- "FigureS11_partial_regression_h3k9me3_vs_egg_piRNA_DNA_coverage.pdf"
out_file_models <- "FigureS11_h3k9me3_piRNA_DNA_coverage_regression_table.txt"

### Open files ###
master_tab <- fread(file.path(tables_dir, master_file))

### Build long mastertable (nos = control peaks, piwi = piwi KD peaks) ###
master_table <- data.table(TE = c(master_tab$TE, master_tab$TE),
                           genotype = rep(c("nos", "piwi"), each = nrow(master_tab)),
                           emb_pirna = c(master_tab$nos_emb_unfer_pirna, master_tab$piwi_emb_unfer_pirna),
                           dna_cov = c(master_tab$nos_TE_cov, master_tab$piwi_TE_cov),
                           anno_length = c(master_tab$Anno_Length, master_tab$Anno_Length),
                           st4_enrich = c(master_tab$nos_emb_st4_H3K9me3, master_tab$piwi_emb_st4_H3K9me3),
                           st5_enrich = c(master_tab$nos_emb_st5_H3K9me3, master_tab$piwi_emb_st5_H3K9me3),
                           st4_peaks = c(master_tab$control_master_emb_st4_H3K9me3_narrow_peaks, master_tab$piwi_emb_st4_H3K9me3_narrow_peaks),
                           st5_peaks = c(master_tab$control_master_emb_st5_H3K9me3_narrow_peaks, master_tab$piwi_emb_st5_H3K9me3_narrow_peaks)
                           )
# TEs with no peaks are NA in the master table
master_table[is.na(st4_peaks), st4_peaks := 0][is.na(st5_peaks), st5_peaks := 0]

# log2 scale (enrichment is already log2)
master_table[, `:=`(emb_pirna = log2(emb_pirna + 1),
                    dna_cov = log2(dna_cov + 1),
                    anno_length = log2(anno_length + 1),
                    st4_peaks = log2(st4_peaks + 1),
                    st5_peaks = log2(st5_peaks + 1))]

### Define variables ###
h3k9me3_vars <- c("st4_enrich", "st5_enrich", "st4_peaks", "st5_peaks")
h3k9me3_labels <- c("Stage 4 enrichment", "Stage 5 enrichment",
                    "Stage 4 peaks", "Stage 5 peaks")
dna_var <- "dna_cov"
fig_title <- "Adjusted for TE DNA coverage (embryo inputs)"

# ---------------------------------------------------------
# 1. Define the partial regression plotting function
# ---------------------------------------------------------
make_partial_plot <- function(df, y_var, dna_var, y_lab) {

  plot_df <- data.table()
  stats_lines <- c()
  for (geno in c("nos", "piwi")) {
    df_geno <- df[genotype == geno & !is.na(get(y_var))]

    # residuals after regressing out TE DNA content
    y_resid <- resid(lm(df_geno[[y_var]] ~ df_geno[[dna_var]]))
    x_resid <- resid(lm(df_geno$emb_pirna ~ df_geno[[dna_var]]))
    plot_df <- rbind(plot_df, data.table(TE = df_geno$TE, genotype = geno,
                                         x_resid = x_resid, y_resid = y_resid))

    # full model: piRNA coefficient and partial correlation
    full_model <- lm(df_geno[[y_var]] ~ df_geno$emb_pirna + df_geno[[dna_var]])
    coef_tab <- summary(full_model)$coefficients
    partial_r <- cor(x_resid, y_resid)
    p_fmt <- ifelse(coef_tab[2, 4] < 0.001, "< 0.001", paste0("= ", signif(coef_tab[2, 4], 3)))
    stats_lines <- c(stats_lines, paste0(geno, ": partial r = ", round(partial_r, 3), ", p ", p_fmt))
  }
  stats_label <- paste(stats_lines, collapse = "\n")

  p <- ggplot(plot_df, aes(x = x_resid, y = y_resid)) +

    geom_point(aes(color = genotype), size = 2, alpha = 0.6) +

    geom_smooth(aes(color = genotype), method = "lm", se = TRUE) +

    annotate("text", x = -Inf, y = Inf, label = stats_label,
             hjust = -0.05, vjust = 1.5, size = 4.5, fontface = "bold") +

    labs(title = y_lab, x = "Embryo piRNA (residual)", y = "H3K9me3 (residual)") +
    scale_color_manual(values = c("nos" = "darkblue", "piwi" = "darkred")) +
    theme_classic(base_size = 14)

  return(p)
}

# ---------------------------------------------------------
# 2. Partial regression plots (2x2)
# ---------------------------------------------------------
plot_list <- list()
for (i in seq_along(h3k9me3_vars)) {
  plot_list[[i]] <- make_partial_plot(master_table, y_var = h3k9me3_vars[i], dna_var = dna_var,
                                      y_lab = h3k9me3_labels[i])
}

# Row 1 = enrichment, Row 2 = peaks; Column 1 = Stage 4, Column 2 = Stage 5
final_2x2_plot <- (plot_list[[1]] | plot_list[[2]]) /
  (plot_list[[3]] | plot_list[[4]]) +
  plot_layout(guides = "collect") +
  plot_annotation(title = fig_title,
                  theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))) &
  theme(legend.position = "bottom")

ggsave(paste0(out_dir, out_file),
       plot = final_2x2_plot,
       device = "pdf",
       width = 12, height = 10, units = "in")

# ---------------------------------------------------------
# 3. Regression table: H3K9me3 ~ egg piRNA + TE DNA content (not in the paper)
# ---------------------------------------------------------
model_results <- data.table()
for (geno in c("nos", "piwi")) {
  df_geno <- master_table[genotype == geno]
  for (y_var in h3k9me3_vars) {
    df_model <- df_geno[!is.na(get(y_var))]
    model_fit <- lm(df_model[[y_var]] ~ df_model$emb_pirna + df_model[[dna_var]])
    coef_tab <- summary(model_fit)$coefficients

    # standardized coefficients so piRNA and DNA content are on the same scale
    std_fit <- lm(scale(df_model[[y_var]]) ~ scale(df_model$emb_pirna) + scale(df_model[[dna_var]]))

    model_results <- rbind(model_results, data.table(
      genotype = geno, h3k9me3 = y_var, dna_content = dna_var, n = nrow(df_model),
      beta_pirna = coef_tab[2, 1], p_pirna = coef_tab[2, 4],
      beta_dna = coef_tab[3, 1], p_dna = coef_tab[3, 4],
      std_beta_pirna = coef(std_fit)[2], std_beta_dna = coef(std_fit)[3],
      r_squared = summary(model_fit)$r.squared))
  }
}

fwrite(model_results, file.path(tables_dir, out_file_models), sep = "\t", quote = F, row.names = F, col.names = T)
