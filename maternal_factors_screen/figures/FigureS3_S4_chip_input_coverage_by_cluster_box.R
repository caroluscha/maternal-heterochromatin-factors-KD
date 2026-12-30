# Organized from: raw/scripts/make_plots/RNAi_screen_check_cov_box.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ggplot2)

### Directories ###
counts_dir   <- "../chip-seq/processed/genome_coverage/10kb/"
metadata_dir <- "../../reference/metadata/"
out_dir      <- "../plots/"

### Files ###
metadata_file <- "piwi_metadata_chip_flybase.tsv"
cluster_file  <- "mel.chip.anova.cluster.bed"
cov_files     <- list.files(counts_dir, pattern = "_mappedtodmel-all-chromosome-r6.61_10kb_sorted_meancov.bed")

### Open Files ###
metadata_tab <- fread(file.path(metadata_dir, metadata_file))[RNAi %in% c("nos", "piwi", "HP1a", "CG14438")][Tissue == "emb_st5"]
cluster_tab  <- fread(file.path("../../reference/tables/", cluster_file))   # all windows: cluster 0 (no significant effect) and clusters 1-4, as in the S3 legend


### Order samples: genotype (nos control first), then replicate ###
geno_order <- c("nos", "piwi", "HP1a", "CG14438")
metadata_tab[, RNAi := factor(RNAi, levels = geno_order)]
setorder(metadata_tab, RNAi, Replicate)

### Name cluster columns ###
setnames(cluster_tab, c("V1", "V2", "V4"), c("chr", "start", "cluster"))
cluster_tab <- cluster_tab[, .(chr, start, cluster)]

### Read mean coverage for one library ID ###
read_cov <- function(id) {
  f <- grep(paste0("^", id, "_"), cov_files, value = TRUE)
  if (length(f) != 1) stop("Expected 1 coverage file for ", id, ", found ", length(f))
  dt <- fread(file.path(counts_dir, f), select = 1:4,
              col.names = c("chr", "start", "end", "meancov"))
  dt[, lib := id]
  dt
}

### Build long table + boxplot for one library type (ChIP or Input) ###
plot_cov <- function(id_col, lib_type) {
  ids <- metadata_tab[[id_col]]
  cov_long <- rbindlist(lapply(ids, read_cov))
  
  # keep only cluster windows present in the coverage files
  # Join on chr + start only: the cluster BED sets end = start + 10000, but the last window of each chromosome is shorter
  cov_long <- merge(cluster_tab, cov_long, by = c("chr", "start"))
  
  # attach genotype / replicate labels
  meta <- metadata_tab[, .(lib = get(id_col), RNAi, Replicate, Sample)]
  cov_long <- merge(cov_long, meta, by = "lib")
  cov_long[, cluster := factor(cluster, levels = 0:4)]
  cov_long[, Sample := factor(Sample, levels = metadata_tab$Sample)]
  
  # Box stats per replicate x cluster (same 1.5*IQR whisker rule as geom_boxplot).
  # Outliers are not drawn, so each panel's y-axis only spans the whiskers.
  box_stats <- cov_long[, {
    q    <- quantile(meancov, c(0.25, 0.5, 0.75), names = FALSE)
    iqr  <- q[3] - q[1]
    .(lower  = q[1],
      middle = q[2],
      upper  = q[3],
      ymin   = min(meancov[meancov >= q[1] - 1.5 * iqr]),
      ymax   = max(meancov[meancov <= q[3] + 1.5 * iqr]))
  }, by = .(Sample, cluster)]
  
  p <- ggplot(box_stats, aes(x = cluster, fill = cluster,
                             ymin = ymin, lower = lower, middle = middle,
                             upper = upper, ymax = ymax)) +
    geom_boxplot(stat = "identity") +
    facet_wrap(~ Sample, ncol = 3, scales = "free_y") +
    labs(x = "Cluster", y = "Mean coverage per 10kb window",
         title = paste(lib_type, "libraries")) +
    theme_bw() +
    theme(legend.position = "none")
  
  list(data = cov_long, stats = box_stats, plot = p)
}

chip_res  <- plot_cov("ChIP",  "ChIP")
input_res <- plot_cov("Input", "Input")

### Save ###
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(out_dir, "FigureS3_piwi_nos_HP1a_sov_H3K9me3_emb_st5_ChIP_cluster_meancov_boxplot.pdf"),
       chip_res$plot, width = 12, height = 9)
ggsave(file.path(out_dir, "FigureS4_piwi_nos_HP1a_sov_H3K9me3_emb_st5_Input_cluster_meancov_boxplot.pdf"),
       input_res$plot, width = 12, height = 9)