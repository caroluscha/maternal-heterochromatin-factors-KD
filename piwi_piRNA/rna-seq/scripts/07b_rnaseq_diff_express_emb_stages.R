# Differential expression between stages (DESeq2, design ~Stage) within each genotype (nos-Gal4, piwi KD)
# Size factors from genes only (controlGenes), so TE changes don't drive the normalization
# Fractional repeat counts (featureCounts --fraction) rounded to integers
# Input:  ../processed/featcounts/<lib>_..._gene_featcounts_star_minus_strand.txt, _repeat_featcounts_star_minus_strand.txt (04)
# Output: ../../../reference/tables/<genotype>_<stage1>_vs_<stage2>_diff_express_all_star.txt -> Fig 4D, S18-S21
# Organized from: raw/piwi_RNA/scripts/processing_data/diff_express_emb_stages.R
# STATUS: reviewed (Dec 30, 2026)
library(DESeq2)
library(dplyr)
library(data.table)

###directories
tables_dir <- "../../../reference/tables/"
metadata_dir <- "../../../reference/metadata/"
featcounts_dir <- "../processed/featcounts/"

###file names
gene_counts_files <- list.files(path = featcounts_dir, pattern = "gene_featcounts_star_minus_strand.txt") %>%
  grep(pattern = "summary", invert = T, value = T)
rep_counts_files <- list.files(path = featcounts_dir, pattern = "repeat_featcounts_star_minus_strand.txt") %>%
  grep(pattern = "summary", invert = T, value = T)

RNA_meta_file <- "piwi_metadata_RNA.tsv"

###stage pairs per genotype (stage1 vs stage2); piwi has no stage-5 libraries
stage_pairs <- list(
  nos  = list(stages_all1 = c("ova",       "emb_st2_3", "emb_st4E", "emb_st4L", "emb_st5E", "emb_st2_3"),
              stages_all2 = c("emb_st2_3", "emb_st4E",  "emb_st4L", "emb_st5E", "emb_st5L", "emb_st4L")),
  piwi = list(stages_all1 = c("ova",       "emb_st2_3", "emb_st4E", "emb_st2_3"),
              stages_all2 = c("emb_st2_3", "emb_st4E",  "emb_st4L", "emb_st4L"))
)

for (genotype in names(stage_pairs)) {
meta_all <- fread(file = file.path(metadata_dir, RNA_meta_file), sep = "\t", header = T) [RNAi == genotype]
stages_all1 <- stage_pairs[[genotype]]$stages_all1
stages_all2 <- stage_pairs[[genotype]]$stages_all2

first_nos_lib <- meta_all$Library_name[1]
first_nos_gene_file <- grep(first_nos_lib, gene_counts_files, value = T)
gene_list <- fread(file.path(featcounts_dir, first_nos_gene_file))[,1]
first_nos_rep_file <- grep(first_nos_lib, rep_counts_files, value = T)
repeat_list <- fread(file.path(featcounts_dir, first_nos_rep_file))[,1]

for (i in seq_along(stages_all1)){
#stage for this loop
  stge1 <- stages_all1[i]
  stge2 <- stages_all2[i]
  print(stge1)
  print(stge2)
  stge1_meta <- meta_all[Stage == stge1]
  stge2_meta <- meta_all[Stage == stge2]

  meta_stge <- rbind(stge1_meta, stge2_meta)

  counts_tab <- rbind(gene_list, repeat_list)

  for (j in seq_along(meta_stge$Library_name)) {

    lib_name <- meta_stge$Library_name[j]
    count_name <- paste0(meta_stge$Sample[j])

    gene_counts_file <- grep(lib_name, gene_counts_files, value = T)
    gene_counts <- fread(file.path(featcounts_dir, gene_counts_file))[[7]]

    rep_counts_file <- grep(lib_name, rep_counts_files, value = T)
    rep_counts <- fread(file.path(featcounts_dir, rep_counts_file))[[7]]

    all_counts <- as.integer(round(c(gene_counts, rep_counts)))

    counts_tab <- counts_tab[,(count_name) := all_counts]

  }
  counts_mat <- as.data.frame(counts_tab)

  dds <- DESeqDataSetFromMatrix(countData = counts_mat,
                              colData = meta_stge,
                              design = ~Stage,
                              tidy = T)
  is_gene <- rownames(dds) %in% gene_list$Geneid
  dds <- estimateSizeFactors(dds, controlGenes = is_gene)

  des <- DESeq(dds)
  res <- results(des)
  res_dataframe <- data.frame("Geneid" = rownames(res),res)

  outfile <- paste0(genotype, "_", stge1, "_vs_",stge2, "_diff_express_all_star.txt")

  fwrite(res_dataframe, file = paste0(tables_dir,outfile), row.names = F, col.names = T, quote = F)

}
}

