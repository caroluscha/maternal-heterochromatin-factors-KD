# Organized from: raw/piwi_chip/scripts/make_plots/overlap_peaks_venn_nos_st5_vs_KD_st5.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(VennDiagram)
library(grid)
library(gridExtra)

# 2x2 grid of Venn diagrams: each knockdown's st5 narrow peaks vs nos-Gal4 st5 narrow peaks.

genotypes <- c("nos_emb_st5_H3K9me3_narrow",
               "Add_emb_st5_H3K9me3_narrow",
               "HP1a_emb_st5_H3K9me3_narrow",
               "bon_emb_st5_H3K9me3_narrow",
               "CG14438_emb_st5_H3K9me3_narrow"
               )

### Directories ###
peaks_dir <- "../chip-seq/processed/peaks/"
overlap_peaks_dir <- "../chip-seq/processed/peaks/peaks_overlap/"
out_dir <- "../plots/"
dir.create(out_dir, showWarnings = F)


### Files ###

#Overlap files# (KD peaks that overlap nos st5 peaks; made with chip-seq/scripts/14_chipseq_peaks_overlap.sh)
Add_nos_st5_overlap_file <- "Add_emb_st5_H3K9me3_nos_emb_st5_H3K9me3_overlap_narrow_peaks.narrowPeak"
HP1a_nos_st5_overlap_file <- "HP1a_emb_st5_H3K9me3_nos_emb_st5_H3K9me3_overlap_narrow_peaks.narrowPeak"
bon_nos_st5_overlap_file <- "bon_emb_st5_H3K9me3_nos_emb_st5_H3K9me3_overlap_narrow_peaks.narrowPeak"
CG14438_nos_st5_overlap_file <- "CG14438_emb_st5_H3K9me3_nos_emb_st5_H3K9me3_overlap_narrow_peaks.narrowPeak"

#Peak files#
nos_st5_peaks_file <- "nos_emb_st5_H3K9me3_narrow_peaks.narrowPeak"
Add_st5_peaks_file <- "Add_emb_st5_H3K9me3_narrow_peaks.narrowPeak"
HP1a_st5_peaks_file <- "HP1a_emb_st5_H3K9me3_narrow_peaks.narrowPeak"
bon_st5_peaks_file <- "bon_emb_st5_H3K9me3_narrow_peaks.narrowPeak"
CG14438_st5_peaks_file <- "CG14438_emb_st5_H3K9me3_narrow_peaks.narrowPeak"


### Overlap numbers ###
Add_nos_st5_overlap_num <- nrow(fread(file.path(overlap_peaks_dir, Add_nos_st5_overlap_file)))
HP1a_nos_st5_overlap_num <- nrow(fread(file.path(overlap_peaks_dir, HP1a_nos_st5_overlap_file)))
bon_nos_st5_overlap_num <- nrow(fread(file.path(overlap_peaks_dir, bon_nos_st5_overlap_file)))
CG14438_nos_st5_overlap_num <- nrow(fread(file.path(overlap_peaks_dir, CG14438_nos_st5_overlap_file)))

### Total peak numbers ###
nos_st5_peaks_num <- nrow(fread(file.path(peaks_dir, genotypes[1], nos_st5_peaks_file)))
Add_st5_peaks_num <- nrow(fread(file.path(peaks_dir, genotypes[2], Add_st5_peaks_file)))
HP1a_st5_peaks_num <- nrow(fread(file.path(peaks_dir, genotypes[3], HP1a_st5_peaks_file)))
bon_st5_peaks_num <- nrow(fread(file.path(peaks_dir, genotypes[4], bon_st5_peaks_file)))
CG14438_st5_peaks_num <- nrow(fread(file.path(peaks_dir, genotypes[5], CG14438_st5_peaks_file)))


### Making Venn Diagrams of peak overlaps ###
make_st5_venn <- function(kd_peaks_num, overlap_num, kd_label) {
  draw.pairwise.venn(
    area1 = nos_st5_peaks_num ,          # Total size of Set 1 (Unique to 1 + Overlap)
    area2 = kd_peaks_num ,               # Total size of Set 2 (Unique to 2 + Overlap)
    cross.area = overlap_num,            # The number of items shared by both sets
    category = c( "nos-Gal4 St5 Peaks", kd_label),
    fill = c("skyblue", "pink"),
    scaled = T,
    euler.d = T,
    cex = 1.5,           # Text size for the numbers
    cat.cex = 1.5,       # Text size for the category labels
    cat.pos = c(0, 0),       # <--- Moves both labels to 12 o'clock (top)
    cat.dist = c(0.05, 0.05)
  )
}

#nos vs Add / HP1a / bon / sov stage 5
Add_nos_st5_venn <- make_st5_venn(Add_st5_peaks_num, Add_nos_st5_overlap_num, "Add KD St5 Peaks")
HP1a_nos_st5_venn <- make_st5_venn(HP1a_st5_peaks_num, HP1a_nos_st5_overlap_num, "HP1a KD St5 Peaks")
bon_nos_st5_venn <- make_st5_venn(bon_st5_peaks_num, bon_nos_st5_overlap_num, "bon KD St5 Peaks")
CG14438_nos_st5_venn <- make_st5_venn(CG14438_st5_peaks_num, CG14438_nos_st5_overlap_num, "sov KD St5 Peaks")

g1 <- gTree(children = Add_nos_st5_venn)
g2 <- gTree(children = HP1a_nos_st5_venn)
g3 <- gTree(children = bon_nos_st5_venn)
g4 <- gTree(children = CG14438_nos_st5_venn)

out_venn_genos <- "FigureS6_HP1a_bon_sov_Add_vs_nos_peaks_st5_venn.pdf"
pdf(file.path(out_dir, out_venn_genos), width = 16, height = 16)
grid.arrange(g1, g2, g3, g4, ncol = 2, nrow = 2)
dev.off()

png(file.path(out_dir, sub("\\.pdf$", ".png", out_venn_genos)), width = 16, height = 16, units = "in", res = 300)
grid.arrange(g1, g2, g3, g4, ncol = 2, nrow = 2)
dev.off()
