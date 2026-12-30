#!/bin/bash
# featureCounts on TE consensus
# Organized from: raw/piwi_small_RNA/scripts/processing_data/get_featurecounts_TEcon.sh
# STATUS: reviewed (Dec 30, 2026)
#Job name:
#SBATCH --job-name=featcounts
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

# Run from piwi_piRNA/small-rna-seq/scripts/
# Counts of 23-30 nt reads per TE consensus, unstranded (-s 0), plus (-s 1) and minus (-s 2) strand; multimappers split (-M --fraction)
# Input:  ../processed/genome_alignments/<lib>_ncRNAfiltered_mappedtodmel_transposon_sequence_set_23_30bp_filtered.sorted.bam (04)
#         ../../../reference/annotations/dmel_transposon_sequence_set.saf (setup 05)
# Output: ../processed/featcounts/<lib>_..._23_30bp_{,plus_strand_,minus_strand_}TEcon_featcounts.txt -> 11a

set -euo pipefail

bam_dir=$(readlink -f "../processed/genome_alignments")
anno_dir=$(readlink -f ../../../reference/annotations)
saf_TEcon="${anno_dir}/dmel_transposon_sequence_set.saf"

mkdir -p "../processed/featcounts"
out_dir=$(readlink -f "../processed/featcounts")
end_pattern=_23_30bp_filtered.sorted.bam
readarray -t sorted_bam < <(find "${bam_dir}" -maxdepth 1 -type f -name "*_mappedtodmel_transposon_sequence_set${end_pattern}" -printf "%f\n")

for i in ${!sorted_bam[@]}
do
    bam=${bam_dir}/${sorted_bam[$i]}
    out=${sorted_bam[$i]/$end_pattern/}

    out_file_TEcon_both=${out_dir}/${out}_23_30bp_TEcon_featcounts.txt #both strands
    out_file_TEcon_plus=${out_dir}/${out}_23_30bp_plus_strand_TEcon_featcounts.txt #plus strand
    out_file_TEcon_minus=${out_dir}/${out}_23_30bp_minus_strand_TEcon_featcounts.txt #minus strand

    echo ""
    echo "bam file: "$bam
    echo "TEcon saf file: "$saf_TEcon
    echo "both strand file: "$out_file_TEcon_both
    echo "plus strand file: "$out_file_TEcon_plus
    echo "minus strand file: "$out_file_TEcon_minus

    featureCounts -s 0 -M --fraction -F SAF -T 12 -a $saf_TEcon -o $out_file_TEcon_both $bam #both strands
    featureCounts -s 1 -M --fraction -F SAF -T 12 -a $saf_TEcon -o $out_file_TEcon_plus $bam #plus strand
    featureCounts -s 2 -M --fraction -F SAF -T 12 -a $saf_TEcon -o $out_file_TEcon_minus $bam #minus strand
done
