#!/bin/bash
# Parse the RepeatMasker .out into a BED of TE insertions with their consensus coordinates
# Organized from: raw/piwi_chip/scripts/processing_data/peak_on_TEcon.sh (step 1, moved out of piwi ChIP 14a)
# STATUS: reviewed (Dec 30, 2026)

# Run from reference/scripts/setup/
# Input:  ../../annotations/dmel-all-chromosome-r6.61.fasta.out (RepeatMasker output)
# Output: ../../annotations/dmel-all-chromosome-r6.61_rm_parsed.bed
#         columns: chr, start, end, TE name, family, strand, consensus start, consensus end, consensus left -> piwi ChIP 14a, Fig 3F-G

set -euo pipefail

RM_OUT="../../annotations/dmel-all-chromosome-r6.61.fasta.out"
TE_BED="../../annotations/dmel-all-chromosome-r6.61_rm_parsed.bed"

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
    gsub(/\(|\)/, "", c_start)
    gsub(/\(|\)/, "", c_end)
    gsub(/\(|\)/, "", c_left)

    print chr"\t"start"\t"end"\t"te_name"\t"te_family"\t"strand"\t"c_start"\t"c_end"\t"c_left
}' "$RM_OUT" > "$TE_BED"
