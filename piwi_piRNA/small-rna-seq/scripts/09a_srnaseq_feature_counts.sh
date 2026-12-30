#!/bin/bash
# featureCounts of small RNAs
# Organized from: raw/piwi_small_RNA/scripts/processing_data/get_featurecounts.sh
# STATUS: reviewed (Dec 30, 2026)
#Job name:
#SBATCH --job-name=featcounts
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

# Run from piwi_piRNA/small-rna-seq/scripts/
# Repeat (RepeatMasker TE) counts of 23-30 nt reads on the genome, unstranded (-s 0), plus (-s 1) and minus (-s 2) strand,
# multimappers and overlaps split (-M -O --fraction); miRNA counts from the miRNA mapping (-s 0)
# Input:  ../processed/genome_alignments/<lib>_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_23_30bp_filtered.sorted.bam (04)
#         ../processed/genome_alignments/<lib>_mappedtodmel_mature_DNA.sorted.bam (02)
#         ../../../reference/annotations/dmel-all-chromosome-r6.61.fasta_rm.saf, dmel_mature_DNA.fasta.saf (setup 11)
# Output: ../processed/featcounts/<lib>_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_23_30bp_{,plus_strand_,minus_strand_}repeat_featcounts.txt
#         ../processed/featcounts/<lib>_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_mirna_featcounts.txt
#         -> 10a-c (miRNA controls), 11a (relative abundance), 12 (piRNA DESeq2)

set -euo pipefail

bam_dir=$(readlink -f "../processed/genome_alignments")
anno_dir=$(readlink -f ../../../reference/annotations)
saf_gene="${anno_dir}/dmel-all-r6.61_gene.saf" #for genes
saf_rep="${anno_dir}/dmel-all-chromosome-r6.61.fasta_rm.saf" #for repeats
saf_mirna="${anno_dir}/dmel_mature_DNA.fasta.saf"

mkdir -p "../processed/featcounts"
out_dir=$(readlink -f "../processed/featcounts")
end_pattern=_23_30bp_filtered.sorted.bam
genome_pattern=_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61
readarray -t sorted_bam < <(find "${bam_dir}" -maxdepth 1 -type f -name "*${genome_pattern}${end_pattern}" -printf "%f\n")

for i in ${!sorted_bam[@]}
do
      bam=${bam_dir}/${sorted_bam[$i]}
      out=${sorted_bam[$i]/$end_pattern/}
      lib=${sorted_bam[$i]/${genome_pattern}${end_pattern}/}
      mirna_bam=${bam_dir}/${lib}_mappedtodmel_mature_DNA.sorted.bam   # same library's miRNA mapping (02)
      [[ -f "$mirna_bam" ]] || { echo "ERROR: missing $mirna_bam" >&2; exit 1; }

      out_file_gene=${out_dir}/${out}_23_30bp_gene_featcounts.txt #for genes
      out_file_rep=${out_dir}/${out}_23_30bp_repeat_featcounts.txt #repeats, both strands
      out_file_rep_plus=${out_dir}/${out}_23_30bp_plus_strand_repeat_featcounts.txt #repeats, plus strand
      out_file_rep_minus=${out_dir}/${out}_23_30bp_minus_strand_repeat_featcounts.txt #repeats, minus strand
      out_file_mirna=${out_dir}/${out}_mirna_featcounts.txt

      echo ""
      echo "bam file: "$bam
      echo "miRNA bam file: "$mirna_bam
      echo "repeat output files: "$out_file_rep" (+ plus/minus strand)"
      echo "miRNA output file: "$out_file_mirna

      featureCounts -s 0 -M -O --fraction -F SAF -T 12 -a $saf_rep -o $out_file_rep $bam #repeats, both strands
      featureCounts -s 1 -M -O --fraction -F SAF -T 12 -a $saf_rep -o $out_file_rep_plus $bam #repeats, plus strand
      featureCounts -s 2 -M -O --fraction -F SAF -T 12 -a $saf_rep -o $out_file_rep_minus $bam #repeats, minus strand
      #featureCounts -s 0 -F SAF -T 12 -a $saf_gene -o $out_file_gene $bam #for genes (not used downstream)
      featureCounts -s 0 -F SAF -T 12 -a "$saf_mirna" -o "$out_file_mirna" "$mirna_bam"

done
