#!/bin/bash
# featureCounts on TE consensus
# Organized from: raw/piwi_small_RNA/scripts/processing_data/get_featurecounts_TEcon.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=featcounts
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

### usage: runCoverage SORTED.BAM#WINDOWFILE#WINDOWSIZE#WORKINGDIRECTORY#GENOMEDIRECTORY
bam_dir=$(readlink -f "../processed/mapped")
anno_dir=$(readlink -f ../../reference/annotations)
saf_TEcon="${anno_dir}/dmel_transposon_sequence_set.saf"

mkdir -p "../processed/counts/featcounts"
out_dir=$(readlink -f "../processed/counts/featcounts")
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
    featureCounts -s 1 -M --fraction -F SAF -T 12 -a $saf_TEcon -o $out_file_TEcon_plus $bam #plus strands
    featureCounts -s 2 -M --fraction -F SAF -T 12 -a $saf_TEcon -o $out_file_TEcon_minus $bam #plus strands
done

#parallel -j 24 runCounts ::: ${inpt_all[@]}

