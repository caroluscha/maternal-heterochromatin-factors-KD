# Table S2: TE families with fewer complementary piRNAs after maternal piwi knockdown
# Counts of the annotated TE families with significantly fewer piRNAs in piwi KD (padj <= 0.05 and log2FC <= -1)
# and with any decrease (log2FC < 0), in ovaries, unfertilized eggs, and both
# Input:  ../../reference/tables/nos_piwi_<tissue>_diff_express_piRNA.txt (small RNA 12, unstranded)
#         ../../reference/tables/piwi_project_TE_data_master_table.txt (integrative 01; the TE families)
# Output: ../plots/TableS2_TE_families_fewer_piRNAs.txt
library(data.table)

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = F)

### Files ###
TE_master_file <- "piwi_project_TE_data_master_table.txt"
out_file <- "TableS2_TE_families_fewer_piRNAs.txt"

### Define variables ###
tissues_all <- c("ova", "emb_unfer")
padj_cut <- 0.05
lfc_cut  <- -1

TE_list <- fread(file.path(tables_dir, TE_master_file))$TE

### TE families with fewer piRNAs in piwi KD, per tissue ###
sig_list <- list(); dec_list <- list()
for (tissue in tissues_all) {
  diff_express_tab <- fread(file.path(tables_dir, paste0("nos_piwi_", tissue, "_diff_express_piRNA.txt")))[Geneid %in% TE_list]
  sig_list[[tissue]] <- diff_express_tab[!is.na(padj) & padj <= padj_cut & log2FoldChange <= lfc_cut, Geneid]
  dec_list[[tissue]] <- diff_express_tab[!is.na(log2FoldChange) & log2FoldChange < 0, Geneid]
}
n_TE <- length(TE_list)

count_tab <- data.table(
  Sample = c("Ovaries", "Unfertilized eggs", "Both"),
  Significantly_fewer = paste0(c(length(sig_list$ova), length(sig_list$emb_unfer),
                                 length(intersect(sig_list$ova, sig_list$emb_unfer))), " / ", n_TE),
  Any_decrease = paste0(c(length(dec_list$ova), length(dec_list$emb_unfer),
                          length(intersect(dec_list$ova, dec_list$emb_unfer))), " / ", n_TE)
)

fwrite(count_tab, file.path(out_dir, out_file), sep = "\t", quote = F)
