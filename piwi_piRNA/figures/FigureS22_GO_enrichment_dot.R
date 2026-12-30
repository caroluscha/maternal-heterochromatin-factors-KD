# Figure S22: GO biological processes enriched among piwi KD vs nos-Gal4 DE genes, per stage and direction (clusterProfiler)
# Input:  ../../reference/tables/piwi_vs_nos_DE_genes_by_stage.txt (integrative 02)
#         ../../reference/tables/nos_piwi_<stage>_diff_express_all_star.txt (RNA-seq 07a; tested genes = background)
#         ../../reference/annotations/feature_beds/dmel-all-r6.61_coding_genes_only.bed
# Output: ../plots/FigureS22_piwi_vs_nos_GO_BP_dotplot.pdf
#         ../../reference/tables/piwi_vs_nos_GO_BP_enrichment{,_significant}.txt
#
# One-time install:
#   install.packages("BiocManager")
#   BiocManager::install(c("clusterProfiler", "org.Dm.eg.db"))

library(data.table)
library(dplyr)
library(ggplot2)
library(clusterProfiler)
library(org.Dm.eg.db)

### Directories ###
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = F)

### File names ###
de_file <- "piwi_vs_nos_DE_genes_by_stage.txt"          # from integrative/02_extract_DE_genes_nos_piwi.R
diff_express_files <- list.files(path = tables_dir, pattern = "_diff_express_all_star.txt") %>%
  grep(pattern = "sRNA", invert = T, value = T)
coding_gene_list_file <- "dmel-all-r6.61_coding_genes_only.bed"

out_table_all <- "piwi_vs_nos_GO_BP_enrichment.txt"
out_table_sig <- "piwi_vs_nos_GO_BP_enrichment_significant.txt"
out_plot      <- "FigureS22_piwi_vs_nos_GO_BP_dotplot.pdf"

### Settings ###
stages_all    <- c("ova", "emb_st2_3", "emb_st4E", "emb_st4L")
stages_labels <- c("Ovaries", "Embryo Stage 2/3", "Embryo Stage 4E", "Embryo Stage 4L")
ontology      <- "BP"     # "BP", "MF", "CC" or "ALL"
padj_cut      <- 0.05
min_gs        <- 10       # GO term size limits
max_gs        <- 500
top_n_plot    <- 6        # terms per list in the dot plot

### Open files ###
de_tab <- fread(file.path(tables_dir, de_file))
coding_gene_list_tab <- fread(file.path(anno_dir, "feature_beds", coding_gene_list_file))
coding_gene_list <- sub(x = coding_gene_list_tab$V10, pattern = ".*Name=", replacement = "") %>%
  sub(pattern = ";.*", replacement = "")

### Gene symbol -> FlyBase ID ###
# Tries current symbols first, then aliases (catches outdated CG names)
# bitr() stops with an error (instead of returning nothing) when none of the names match,
# so each lookup is wrapped in tryCatch
safe_bitr <- function(keys, from) {
  if (length(keys) == 0) return(NULL)
  tryCatch(suppressWarnings(bitr(keys, fromType = from, toType = "FLYBASE", OrgDb = org.Dm.eg.db)),
           error = function(e) NULL)
}

to_fbgn <- function(genes) {
  m1 <- safe_bitr(genes, "SYMBOL")
  if (is.null(m1)) m1 <- data.frame(SYMBOL = character(), FLYBASE = character())
  left <- setdiff(genes, m1$SYMBOL)
  m2 <- safe_bitr(left, "ALIAS")
  if (!is.null(m2) && nrow(m2)) {
    m2 <- m2[!duplicated(m2$ALIAS) & !(m2$ALIAS %in% m2$ALIAS[duplicated(m2$ALIAS)]), ]   # drop ambiguous aliases
    names(m2)[1] <- "SYMBOL"
    m1 <- rbind(m1, m2)
  }
  m1[!duplicated(m1$SYMBOL), ]
}

### Background per stage: all coding genes DESeq2 actually tested (non-NA padj) ###
find_genotype_file <- function(stge) {
  f <- diff_express_files
  f <- f[grepl("nos", f) & grepl("piwi", f) & grepl(stge, f, fixed = TRUE)]
  f <- f[!grepl("_vs_emb_", f)]
  if (length(f) != 1) stop("Expected 1 piwi-vs-nos file for '", stge, "', found: ", paste(f, collapse = ", "))
  f
}

universe_list <- lapply(seq_along(stages_all), function(i) {
  tab <- fread(file.path(tables_dir, find_genotype_file(stages_all[i])))
  tested <- tab[Geneid %in% coding_gene_list & !is.na(padj), Geneid]
  to_fbgn(tested)$FLYBASE
})
names(universe_list) <- stages_labels

### Run enrichGO for each stage x direction ###
res_list <- list()
for (stage_label in stages_labels) {
  for (dir in c("Up in piwi KD", "Down in piwi KD")) {
    genes <- de_tab[stage == stage_label & direction == dir, Geneid]
    if (length(genes) < 5) next
    fb <- to_fbgn(genes)
    message(stage_label, " | ", dir, ": ", nrow(fb), " of ", length(genes), " genes mapped")
    
    ego <- enrichGO(gene          = fb$FLYBASE,
                    universe      = universe_list[[stage_label]],
                    OrgDb         = org.Dm.eg.db,
                    keyType       = "FLYBASE",
                    ont           = ontology,
                    pAdjustMethod = "BH",
                    pvalueCutoff  = 1,          # keep everything; filter on p.adjust below
                    qvalueCutoff  = 1,
                    minGSSize     = min_gs,
                    maxGSSize     = max_gs,
                    readable      = TRUE)       # gene symbols in the output
    if (is.null(ego) || nrow(as.data.frame(ego)) == 0) next
    
    # Collapse near-identical parent/child terms
    ego <- simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
    
    df <- as.data.table(as.data.frame(ego))
    df[, `:=`(stage = stage_label, direction = dir)]
    res_list[[paste(stage_label, dir)]] <- df
  }
}

res <- rbindlist(res_list, fill = TRUE)
setcolorder(res, c("stage", "direction"))
fwrite(res, file.path(tables_dir, out_table_all), sep = "\t")
sig <- res[p.adjust <= padj_cut]
fwrite(sig, file.path(tables_dir, out_table_sig), sep = "\t")

### Dot plot of the top terms for EVERY list ###
# Takes the top terms by raw p-value from all results, so lists with nothing significant still appear.
# Terms passing padj_cut are filled circles; terms that don't are open circles (exploratory only).
plot_tab <- res[order(pvalue), head(.SD, top_n_plot), by = .(stage, direction)]
plot_tab[, significant := factor(ifelse(p.adjust <= padj_cut, paste0("adj. p ≤ ", padj_cut), "not significant"),
                                 levels = c(paste0("adj. p ≤ ", padj_cut), "not significant"))]
plot_tab[, gene_ratio := sapply(GeneRatio, function(x) eval(parse(text = x)))]
plot_tab[, list_label := paste0(sub("Embryo ", "", stage), "\n", sub(" in piwi KD", "", direction))]
list_order <- unique(plot_tab[order(match(stage, stages_labels), direction), list_label])
plot_tab[, list_label := factor(list_label, levels = list_order)]
plot_tab[, Description := factor(Description, levels = rev(unique(Description)))]

p <- ggplot(plot_tab, aes(x = list_label, y = Description, size = Count,
                          colour = -log10(pvalue), shape = significant)) +
  geom_point(stroke = 1) +
  scale_colour_viridis_c(name = "-log10(p)") +
  scale_shape_manual(name = NULL, values = c(16, 1), drop = FALSE) +   # filled = significant, open = not
  scale_size_continuous(name = "Genes", range = c(2, 7)) +
  scale_y_discrete(labels = scales::label_wrap(40)) +
  labs(x = NULL, y = NULL, title = paste0("GO ", ontology, ": piwi KD vs nos-Gal4 DE genes")) +
  theme_bw() +
  theme(axis.text.y = element_text(size = 10),
        axis.text.x = element_text(size = 10),
        plot.title  = element_text(size = 12, hjust = 0))

ggsave(file.path(out_dir, out_plot), plot = p, device = cairo_pdf,   # cairo for the ≤ symbol
       width = 10, height = 0.25 * nlevels(plot_tab$Description) + 2, units = "in")
