# Table S1: reduction of piwi RNA after maternal germline knockdown (DESeq2, piwi KD vs nos-Gal4)
# Input:  ../../reference/tables/nos_piwi_<stage>_diff_express_all_star.txt (RNA-seq 07a)
# Output: ../plots/TableS1_piwi_knockdown_DESeq2.txt
library(data.table)

### Directories ###
tables_dir <- "../../reference/tables/"
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = F)

### Files ###
out_file <- "TableS1_piwi_knockdown_DESeq2.txt"

### Define variables ###
stages_all    <- c("ova", "emb_st2_3", "emb_st4E", "emb_st4L")
stages_labels <- c("Ovaries", "Embryos, stage 2/3", "Embryos, early stage 4", "Embryos, late stage 4")

### piwi row from each genotype comparison ###
piwi_tab <- rbindlist(lapply(seq_along(stages_all), function(i) {
  diff_express_tab <- fread(file.path(tables_dir, paste0("nos_piwi_", stages_all[i], "_diff_express_all_star.txt")))
  diff_express_tab[Geneid == "piwi", .(Sample = stages_labels[i],
                                       log2FoldChange = round(log2FoldChange, 2),
                                       padj = signif(padj, 2))]
}))

fwrite(piwi_tab, file.path(out_dir, out_file), sep = "\t", quote = F)
