# Differentially expressed coding genes, piwi KD vs nos-Gal4, at each stage (padj <= 0.05, |log2FC| >= 1), with maternal-decay genes flagged
# Input:  ../../reference/tables/nos_piwi_<stage>_diff_express_all_star.txt (RNA-seq 07a)
#         ../../reference/annotations/feature_beds/dmel-all-r6.61_coding_genes_only.bed; ../../reference/tables/maternal_decay_only_gene_list.txt
# Output: ../../reference/tables/piwi_vs_nos_DE_genes_by_stage.txt (one row per gene per stage) -> Fig S22
#         ../../reference/tables/piwi_vs_nos_DE_genes_summary.txt (one row per gene)
# Organized from: raw/scripts/processing_data/extract_DE_genes_nos_piwi.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(dplyr)

### Directories ###
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"

### File names ###
diff_express_files <- list.files(path = tables_dir, pattern = "_diff_express_all_star.txt") %>%
  grep(pattern = "sRNA", invert = T, value = T)
coding_gene_list_file <- "dmel-all-r6.61_coding_genes_only.bed"
maternal_decay_gene_list_file <- "maternal_decay_only_gene_list.txt"

out_file_long <- "piwi_vs_nos_DE_genes_by_stage.txt"      # one row per gene per stage
out_file_wide <- "piwi_vs_nos_DE_genes_summary.txt"       # one row per gene

### Open files ###
coding_gene_list_tab <- fread(file.path(anno_dir, "feature_beds", coding_gene_list_file))
maternal_decay_gene_list <- fread(file.path(tables_dir, maternal_decay_gene_list_file))[[1]]

coding_gene_list <- sub(x = coding_gene_list_tab$V10, pattern = ".*Name=", replacement = "") %>%
  sub(pattern = ";.*", replacement = "")

### Define variables ###
stages_all    <- c("ova", "emb_st2_3", "emb_st4E", "emb_st4L")
stages_labels <- c("Ovaries", "Embryo Stage 2/3", "Embryo Stage 4E", "Embryo Stage 4L")

padj_cut <- 0.05     # same cutoffs as the volcano plots
lfc_cut  <- 1

# Positive log2FC = higher in piwi KD (same convention as the volcano script)
flip_sign <- FALSE

find_genotype_file <- function(stge) {
  f <- diff_express_files
  f <- f[grepl("nos", f) & grepl("piwi", f) & grepl(stge, f, fixed = TRUE)]
  f <- f[!grepl("_vs_emb_", f)]
  if (length(f) != 1) {
    stop("Expected 1 piwi-vs-nos file for '", stge, "', found ", length(f), ": ",
         paste(f, collapse = ", "))
  }
  f
}

### Collect significant genes at each stage ###
de_list <- list()

for (i in seq_along(stages_all)) {
  stge <- stages_all[i]
  diff_express_file <- find_genotype_file(stge)
  message(stages_labels[i], ": ", diff_express_file)

  gene_tab <- fread(file.path(tables_dir, diff_express_file))[Geneid %in% coding_gene_list & !is.na(padj)]
  if (flip_sign) gene_tab[, log2FoldChange := -log2FoldChange]

  sig_tab <- gene_tab[padj <= padj_cut & abs(log2FoldChange) >= lfc_cut,
                      .(Geneid, baseMean, log2FoldChange, padj)]
  sig_tab[, direction := ifelse(log2FoldChange > 0, "Up in piwi KD", "Down in piwi KD")]
  sig_tab[, stage := stages_labels[i]]

  de_list[[i]] <- sig_tab
}

de_tab <- rbindlist(de_list)
de_tab[, stage := factor(stage, levels = stages_labels)]
de_tab[, maternal_decay := Geneid %in% maternal_decay_gene_list]
setcolorder(de_tab, c("Geneid", "stage", "direction", "log2FoldChange", "padj", "baseMean", "maternal_decay"))
setorder(de_tab, stage, direction, padj)

### Long table: one row per gene per stage ###
fwrite(de_tab, file.path(tables_dir, out_file_long), sep = "\t")

### Wide summary: one row per gene, which stages and direction ###
# Each stage column is "Up", "Down" or blank
summary_tab <- dcast(de_tab, Geneid + maternal_decay ~ stage,
                     value.var = "direction",
                     fun.aggregate = function(x) if (length(x)) sub(" in piwi KD", "", x[1]) else "",
                     fill = "")
stage_cols <- intersect(stages_labels, names(summary_tab))
summary_tab[, n_stages_DE := rowSums(.SD != ""), .SDcols = stage_cols]
summary_tab[, stages_DE := apply(.SD, 1, function(r) paste(stage_cols[r != ""], collapse = "; ")),
            .SDcols = stage_cols]
setorder(summary_tab, -n_stages_DE, Geneid)

fwrite(summary_tab, file.path(tables_dir, out_file_wide), sep = "\t")

### Quick counts to the console ###
print(de_tab[, .N, by = .(stage, direction)][order(stage, direction)])
message("Wrote ", nrow(de_tab), " rows to ", out_file_long,
        " and ", nrow(summary_tab), " genes to ", out_file_wide)