#!/bin/bash
# RepeatMasker .out to BED: all repeats, and TEs only (DNA, LINE, LTR, RC)
# Rebuilt Dec 30, 2026 (no original script found; checked against the original BEDs: same rows)
# STATUS: reviewed (Dec 30, 2026)

# Run from reference/scripts/setup/ after 00 and before 03 and 06
# Input:  ../../annotations/dmel-all-chromosome-r6.61.fasta.out (RepeatMasker output)
# Output: ../../annotations/dmel-all-chromosome-r6.61.fasta_rm.bed -> setup 03 (repeat SAF), setup 08 (all-repeat density)
#         ../../annotations/feature_beds/dmel-all-chromosome-r6.61.fasta_rm_TE_only.sorted.bed
#           -> setup 06 (per-family BEDs), setup 08, ChIP feature split (both papers), small RNA 06
# BED columns: chr, start (0-based), end, repeat name, length, strand, class, family ("unknown" if none), -1.0, RepeatMasker ID

set -euo pipefail

anno_dir=$(readlink -f ../../annotations)
bed_dir="$anno_dir/feature_beds"
mkdir -p "$bed_dir"

RM_OUT="$anno_dir/dmel-all-chromosome-r6.61.fasta.out"
RM_BED="$anno_dir/dmel-all-chromosome-r6.61.fasta_rm.bed"
TE_BED="$bed_dir/dmel-all-chromosome-r6.61.fasta_rm_TE_only.sorted.bed"

# skip the 3 header lines; C strand -> "-"
awk 'NR>3 && NF>=14 {
    start = $6 - 1
    strand = ($9 == "C") ? "-" : "+"
    n = split($11, cf, "/")
    family = (n > 1) ? cf[2] : "unknown"
    print $5"\t"start"\t"$7"\t"$10"\t"$7-start"\t"strand"\t"cf[1]"\t"family"\t-1.0\t"$15
}' "$RM_OUT" | sort -k1,1 -k2,2n > "$RM_BED"

# TEs only
awk '$7=="DNA" || $7=="LINE" || $7=="LTR" || $7=="RC"' "$RM_BED" | sort -k1,1 -k2,2n > "$TE_BED"
