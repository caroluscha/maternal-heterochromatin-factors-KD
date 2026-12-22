# Coordinate calculations for peaks on TE consensus
# Organized from: raw/piwi_chip/scripts/processing_data/calculate_coords.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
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
