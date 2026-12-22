#!/bin/bash
# Project peaks onto TE consensus coordinates
# Organized from: raw/piwi_chip/scripts/processing_data/peak_on_TEcon.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=te_peak_map
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

# ------------------------------------------------------------------------------
# INPUT VARIABLES
# ------------------------------------------------------------------------------

peak_geno="piwi_emb_st5_H3K9me3"
PEAKS_BED="../processed/peaks/${peak_geno}_narrow/${peak_geno}_narrow_peaks.narrowPeak"          # Your input narrow peaks (0-based BED)
RM_OUT="../../reference/anno_dir/dmel-all-chromosome-r6.61.fasta.out"                # Your RepeatMasker .out file
TE_BED="../../reference/anno_dir/dmel-all-chromosome-r6.61_rm_parsed.bed"                # Intermediate BED file for TEs
INTERSECT_OUT="../processed/peaks/peaks_overlap/${peak_geno}_narrow_peaks_over_TEs.bed"    # Output from bedtools
FINAL_OUT="../../reference/tables/${peak_geno}_narrow_peaks_overlap_mapped_TEcon_peaks.tsv" # Final calculated coordinates

echo "Starting pipeline..."

# ------------------------------------------------------------------------------
# STEP 1: Parse RepeatMasker .out to custom BED
# ------------------------------------------------------------------------------
echo "Parsing RepeatMasker output..."
awk 'NR>3 {
    # Skip any empty lines or malformed lines
    if (NF < 14) next;

    strand = ($9 == "C") ? "-" : "+"
    chr = $5
    start = $6 - 1
    end = $7
    te_name = $10
    te_family = $11

    if (strand == "+") {
        c_start = $12
        c_end = $13
        c_left = $14
    } else {
        # For 'C' strand, Col 12 is (left), Col 13 is end, Col 14 is begin
        c_left = $12
        c_end = $13
        c_start = $14
    }

    # Strip parentheses so R only sees numbers
    gsub(/\\(|\\)/, "", c_start)
    gsub(/\\(|\\)/, "", c_end)
    gsub(/\\(|\\)/, "", c_left)

    print chr"\t"start"\t"end"\t"te_name"\t"te_family"\t"strand"\t"c_start"\t"c_end"\t"c_left
}' "$RM_OUT" > "$TE_BED"

# ------------------------------------------------------------------------------
# STEP 2: Intersect peaks with TE annotations
# ------------------------------------------------------------------------------
echo "Intersecting peaks with TEs..."
bedtools intersect -a "$PEAKS_BED" -b "$TE_BED" -wo > "$INTERSECT_OUT"

# ------------------------------------------------------------------------------
# STEP 3: Calculate consensus coordinates using R and data.table
# ------------------------------------------------------------------------------
echo "Calculating consensus coordinates..."

cat << 'EOF' > calculate_coords.R
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
intersect_file <- args[1]
output_file <- args[2]

# 20 Columns: 10 from MACS2 narrowPeak, 9 from parsed RM, 1 from bedtools
col_names <- c(
  "peak_chr", "peak_start", "peak_end", "peak_name", "peak_score", "peak_strand",
  "peak_signal", "peak_pval", "peak_qval", "peak_summit",
  "te_chr", "te_start", "te_end", "te_name", "te_family", "te_strand",
  "c_start", "c_end", "c_left",
  "overlap_bp"
)

# Load data
dt <- fread(intersect_file, col.names = col_names)

# Convert consensus coordinates to numeric
dt[, c("c_start", "c_end", "c_left") := lapply(.SD, as.numeric), .SDcols = c("c_start", "c_end", "c_left")]

# Calculate mapped coordinates
# '-' strand anchors genomic te_start to consensus c_end
dt[, mapped_consensus_start := fcase(
  te_strand == "+", c_start + (peak_start - te_start),
  te_strand == "-", c_end - (peak_end - te_start)
)]

dt[, mapped_consensus_end := fcase(
  te_strand == "+", c_start + (peak_end - te_start),
  te_strand == "-", c_end - (peak_start - te_start)
)]

# Reorder for easier viewing
setcolorder(dt, c("te_family", "te_name", "mapped_consensus_start", "mapped_consensus_end", "peak_name", "overlap_bp"))

# Write the entire data.table to one master file
fwrite(dt, output_file, sep = "\t", quote = FALSE)
EOF

# Execute the R script with the final output file argument
Rscript calculate_coords.R "$INTERSECT_OUT" "$FINAL_OUT"

echo "Pipeline complete. Results saved to $FINAL_OUT."