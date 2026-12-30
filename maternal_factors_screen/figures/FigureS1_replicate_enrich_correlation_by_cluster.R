# Organized from: raw/scripts/make_plots/RNAipaper_FigureS_chip_enrich_repi_cor_by_cluster.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ComplexHeatmap)
library(grid)

### Directories ###
enrich_dir   <- "../chip-seq/processed/enrich/10kb/"
metadata_dir <- "../../reference/metadata/"
out_dir      <- "../plots/"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

### Files ###
metadata_file <- "piwi_metadata_chip_flybase.tsv"
cluster_file  <- "mel.chip.anova.cluster.bed"
tag           <- "cluster"   # used in output file names

### Settings ###
cor_method    <- "spearman"  # "pearson" if you'd rather; set log_transform = TRUE with it
log_transform <- FALSE
pseudo        <- 0.01        # only used if log_transform = TRUE
keep_cluster0 <- TRUE        # FALSE to drop cluster 0 bins
cluster_linkage <- "average" # hclust linkage for ordering samples in the correlation heatmaps

### Open metadata ###
metadata_tab <- fread(file.path(metadata_dir, metadata_file))[RNAi %in% c("nos", "piwi", "HP1a", "CG14438")][Tissue == "emb_st5"]

### Display names: CG14438 is shown as sov in all labels ###
metadata_tab[RNAi == "CG14438", RNAi := "sov"]

### Order samples: genotype (nos control first), then replicate ###
geno_order <- c("nos", "piwi", "HP1a", "sov")
geno_labels <- setNames(c("nos-Gal4", "piwi KD", "HP1a KD", "sov KD"), geno_order)  # display names
metadata_tab[, RNAi := factor(RNAi, levels = geno_order)]
setorder(metadata_tab, RNAi, Replicate)
metadata_tab[, sample := paste0(RNAi, "_", Replicate)]
if (anyDuplicated(metadata_tab$sample)) stop("Duplicate RNAi/Replicate combinations in metadata")
sample_order <- metadata_tab$sample
samp_geno    <- setNames(as.character(metadata_tab$RNAi), metadata_tab$sample)

### Combined enrichment table ###
### If it exists, it is read directly and the .enrich4 files are never touched.
### Delete it to force a fresh read (e.g. after the .enrich4 files are regenerated).
combined_file <- file.path(enrich_dir, "enrich_combined_10kb_emb_st5.tsv")   # cache next to the 10kb enrichment files

if (file.exists(combined_file)) {
  message("Reading combined enrichment table: ", combined_file)
  enrich_tab <- fread(combined_file)
  missing_libs <- setdiff(metadata_tab$ChIP, unique(enrich_tab$ChIP))
  if (length(missing_libs)) stop("Combined table is missing libraries: ", paste(missing_libs, collapse = ", "),
                                 "\nDelete ", combined_file, " to rebuild it.")
  enrich_tab <- enrich_tab[ChIP %in% metadata_tab$ChIP]
} else {
  enrich_files <- list.files(enrich_dir, pattern = "_mappedtodmel-all-chromosome-r6\\.61_10kb\\.enrich4$")
  
  ## Find the file for each ChIP library up front (fails fast)
  enrich_paths <- vapply(metadata_tab$ChIP, function(id) {
    f <- grep(paste0("^", id, "_"), enrich_files, value = TRUE)
    if (length(f) != 1) stop("Expected 1 enrichment file for ", id, ", found ", length(f))
    file.path(enrich_dir, f)
  }, character(1))
  
  ## Read one library (with progress + timing)
  read_enrich <- function(id) {
    t0 <- Sys.time()
    dt <- fread(enrich_paths[[id]], select = 1:4,
                col.names = c("chr", "start", "end", "enrich"),
                showProgress = FALSE)
    dt[, ChIP := id]
    message(sprintf("  read %-12s %8d rows  %5.1fs", id, nrow(dt),
                    as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    dt
  }
  
  message("Reading ", length(enrich_paths), " enrichment files...")
  enrich_tab <- rbindlist(lapply(metadata_tab$ChIP, read_enrich))
  fwrite(enrich_tab, combined_file, sep = "\t")
  message("Wrote combined enrichment table: ", combined_file)
}
enrich_tab[!is.finite(enrich), enrich := NA_real_]   # Inf/NaN from zero-input bins
if (log_transform) enrich_tab[, enrich := log2(enrich + pseudo)]
enrich_tab <- merge(enrich_tab, metadata_tab[, .(ChIP, sample)], by = "ChIP")

bins <- unique(enrich_tab[, .(chr, start)])

### Pairwise correlations for one set of bins ###
cor_mat <- function(d) {
  cor(as.matrix(d[, ..sample_order]), method = cor_method, use = "pairwise.complete.obs")
}

### Correlation heatmap for one cluster (ComplexHeatmap), clustered on 1 - r ###
genotype_cols <- setNames(c("grey30", "#E6AB02", "#66A61E", "#7570B3"), geno_labels)
cor_col_fun   <- circlize::colorRamp2(c(-1, 0, 1), c("#2166AC", "white", "#B2182B"))

cor_heatmap <- function(m, title, show_legend = FALSE) {
  d <- 1 - m
  d[is.na(d)] <- 1                                   # missing r treated as uncorrelated
  dend <- as.dendrogram(hclust(as.dist(d), method = cluster_linkage))
  geno <- factor(geno_labels[samp_geno[rownames(m)]], levels = geno_labels)
  
  Heatmap(m,
          name = paste0(tools::toTitleCase(cor_method), " r"),
          col = cor_col_fun,
          cluster_rows = dend, cluster_columns = dend,
          row_dend_width = unit(8, "mm"), column_dend_height = unit(8, "mm"),
          column_title = title, column_title_gp = gpar(fontsize = 10),
          row_names_gp = gpar(fontsize = 7), column_names_gp = gpar(fontsize = 7),
          rect_gp = gpar(col = "white", lwd = 0.5),
          cell_fun = function(j, i, x, y, w, h, fill) {
            grid.text(sprintf("%.2f", m[i, j]), x, y, gp = gpar(fontsize = 5))
          },
          top_annotation = HeatmapAnnotation(Genotype = geno, col = list(Genotype = genotype_cols),
                                             show_annotation_name = FALSE,
                                             show_legend = show_legend,
                                             simple_anno_size = unit(2.5, "mm")),
          left_annotation = rowAnnotation(Genotype = geno, col = list(Genotype = genotype_cols),
                                          show_annotation_name = FALSE, show_legend = FALSE,
                                          simple_anno_size = unit(2.5, "mm")),
          show_heatmap_legend = show_legend,
          width = unit(7, "cm"), height = unit(7, "cm"))
}

### Assign bins to clusters ###
message("Running ", tag, " (", cluster_file, ")")

cluster_tab <- fread(file.path("../../reference/tables/", cluster_file))   # written by Figure2BC
if (!keep_cluster0) cluster_tab <- cluster_tab[V4 != 0]
setnames(cluster_tab, c("V1", "V2", "V4"), c("chr", "start", "cluster"))
cluster_tab <- cluster_tab[, .(chr, start, cluster)]

## Match bins to cluster windows by chr/start only (V1 and V2)
## (same rule as the TE density box plot script)
bin_cluster <- merge(bins, cluster_tab, by = c("chr", "start"))
if (nrow(bin_cluster) == 0) stop(tag, ": no bins match cluster windows - check chromosome naming (e.g. 'chr2L' vs '2L')")
n_unmatched <- nrow(cluster_tab) - nrow(unique(bin_cluster, by = c("chr", "start")))
if (n_unmatched > 0) message(tag, ": ", n_unmatched, " cluster windows had no chr/start match in the enrichment files")
if (anyDuplicated(bin_cluster, by = c("chr", "start"))) {
  warning(tag, ": some bins fall in >1 cluster; keeping the first")
  bin_cluster <- unique(bin_cluster, by = c("chr", "start"))
}

## Wide table: one row per bin, one column per sample
wide <- dcast(merge(enrich_tab, bin_cluster, by = c("chr", "start")),
              chr + start + cluster ~ sample, value.var = "enrich")

### Correlation matrices per cluster + all bins pooled ###
clusters <- sort(unique(wide$cluster))
mats   <- c(lapply(clusters, function(k) cor_mat(wide[cluster == k])), list(cor_mat(wide)))
labels <- c(as.character(clusters), "All")
n_bins <- c(sapply(clusters, function(k) wide[cluster == k, .N]), nrow(wide))

### Plot: sample x sample correlation heatmap per cluster, each clustered on its own ###
panel_titles <- paste0(ifelse(labels == "All", "All Windows", paste0("Cluster ", labels)), " (n=", n_bins, ")")
n_panels <- length(mats)
ncol_p   <- min(n_panels, 3)
nrow_p   <- ceiling(n_panels / ncol_p)
panel_w  <- 4.0   # inches per panel (raise for more space, lower to tighten)
panel_h  <- 4.2

pdf(file.path(out_dir, paste0("FigureS1_replicate_enrich_correlation_matrix_by_", tag, ".pdf")),
    width = panel_w * ncol_p + 1.2, height = panel_h * nrow_p)
grid.newpage()
pushViewport(viewport(x = 0, y = 0, just = c("left", "bottom"),
                      width = unit(panel_w * ncol_p, "in"),
                      height = unit(1, "npc"),
                      layout = grid.layout(nrow_p, ncol_p)))
for (i in seq_len(n_panels)) {
  pushViewport(viewport(layout.pos.row = ceiling(i / ncol_p),
                        layout.pos.col = (i - 1) %% ncol_p + 1))
  draw(cor_heatmap(mats[[i]], panel_titles[i]), newpage = FALSE)
  upViewport()
}
upViewport()
lgd <- packLegend(
  Legend(col_fun = cor_col_fun, title = paste0(tools::toTitleCase(cor_method), " r"),
         at = c(-1, -0.5, 0, 0.5, 1)),
  Legend(labels = geno_labels, legend_gp = gpar(fill = genotype_cols), title = "Genotype")
)
draw(lgd, x = unit(1, "npc") - unit(0.6, "in"), y = unit(0.5, "npc"))
dev.off()