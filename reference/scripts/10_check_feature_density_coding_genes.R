# QC: feature density of coding genes
# Organized from: raw/scripts/processing_data/check_feat_dens_coding_genes.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)

anno_bed_dir <- "../../reference/annotations/feature_beds/"
feat_dens_dir <- "../../reference/annotations/feat_density/"

coding_gene_file <- "dmel-all-r6.61_coding_genes_only.bed"
feat_dens_coding_file <- "dmel-all-chromosome-r6.61_coding_genes_20kb_featdens.sorted.bed"

coding_genes_tab <- fread(file.path(anno_bed_dir, coding_gene_file))
coding_genes_tab_3R <- coding_genes_tab[V1 == "3R"]

feat_dens_coding_tab <- fread(file.path(feat_dens_dir,feat_dens_coding_file))
feat_dens_coding_tab_3R <- feat_dens_coding_tab[V1 == "3R"]
