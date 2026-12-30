# Organized from: raw/scripts/make_plots/RNAipaper_FigureS_replicate_cov_box.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ComplexHeatmap)
library(circlize)

### Directories ###
enrich_dir   <- "../chip-seq/processed/enrich/10kb/"
metadata_dir <- "../../reference/metadata/"
out_dir      <- "../plots/"

### Files ###
metadata_file <- "piwi_metadata_chip_flybase.tsv"
cluster_file  <- "mel.chip.anova.cluster.bed"
enrich_files  <- list.files(enrich_dir, pattern = "_mappedtodmel-all-chromosome-r6.61_10kb.enrich4")

### Open Files ###
metadata_tab <- fread(file.path(metadata_dir, metadata_file))[RNAi %in% c("nos", "piwi", "HP1a", "CG14438")][Tissue == "emb_st5"]
cluster_tab  <- fread(file.path("../../reference/tables/", cluster_file))[!V4 == 0]


### Order samples: genotype (nos control first), then replicate ###
geno_order <- c("nos", "piwi", "HP1a", "CG14438")
metadata_tab[, RNAi := factor(RNAi, levels = geno_order)]
setorder(metadata_tab, RNAi, Replicate)

### Display labels for genotype splits ###
geno_labels <- c(nos     = "nos-Gal4",
                 piwi    = "piwi KD",
                 HP1a    = "HP1a KD",
                 CG14438 = "sov KD")

### Cluster colours (cluster 0 excluded) ###
cluster_cols <- c("1" = "#E41A1C", "2" = "#377EB8",
                  "3" = "#4DAF4A", "4" = "#984EA3")

### Name cluster columns (cluster 0 already removed above) ###
setnames(cluster_tab, c("V1", "V2", "V4"), c("chr", "start", "cluster"))
cluster_tab <- cluster_tab[, .(chr, start, cluster)]

### Read enrichment for each ChIP sample ###
read_enrich <- function(chip) {
  f <- grep(paste0("^", chip, "_"), enrich_files, value = TRUE)
  if (length(f) != 1) stop("Expected 1 enrichment file for ", chip, ", found ", length(f))
  dt <- fread(file.path(enrich_dir, f), select = 1:4,
              col.names = c("chr", "start", "end", "log2"))
  dt[, ChIP := chip]
  dt
}

enrich_long <- rbindlist(lapply(metadata_tab$ChIP, read_enrich))
enrich_wide <- dcast(enrich_long, chr + start + end ~ ChIP, value.var = "log2")

### Join bins to clusters (keep only windows present in the enrichment files) ###
# Join on chr + start only: the cluster BED sets end = start + 10000, but the last window of each chromosome is shorter
mat_dt <- merge(cluster_tab, enrich_wide, by = c("chr", "start"))
mat_dt <- mat_dt[complete.cases(mat_dt[, metadata_tab$ChIP, with = FALSE])]
setorder(mat_dt, cluster, chr, start)

message(nrow(cluster_tab) - nrow(mat_dt), " cluster windows excluded (not in enrichment files)")

mat <- as.matrix(mat_dt[, metadata_tab$ChIP, with = FALSE])
colnames(mat) <- metadata_tab$Sample

# Clamp infinite log2 values (e.g. zero-count bins) to the colour limits
mat[mat == -Inf] <- -4
mat[mat ==  Inf] <-  4

### Annotations and splits ###
cluster_fac <- factor(mat_dt$cluster, levels = 1:4)

row_anno <- rowAnnotation(
  Cluster = cluster_fac,
  col     = list(Cluster = cluster_cols),
  show_annotation_name = FALSE,
  annotation_legend_param = list(Cluster = list(title = "Cluster"))
)

col_split <- factor(geno_labels[as.character(metadata_tab$RNAi)],
                    levels = geno_labels)

### Heatmap ###
col_fun <- colorRamp2(c(-4, 0, 4), c("blue", "white", "red"))

ht <- Heatmap(
  mat,
  name               = "log2(ChIP/Input)",
  col                = col_fun,
  row_split          = cluster_fac,
  row_title          = NULL, #"Cluster %s",
  row_gap            = unit(2, "mm"),
  cluster_rows       = FALSE,
  cluster_row_slices = FALSE,
  show_row_names     = FALSE,
  left_annotation    = row_anno,
  column_split       = col_split,
  column_gap         = unit(2, "mm"),
  cluster_columns    = FALSE,
  cluster_column_slices = FALSE,
  column_labels      = metadata_tab$Replicate,
  use_raster         = TRUE,
  raster_quality     = 5
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
pdf(file.path(out_dir, "FigureS2_piwi_nos_HP1a_sov_H3K9me3_emb_st5_cluster_heatmap.pdf"), width = 7, height = 9)
draw(ht, merge_legend = TRUE)
dev.off()
