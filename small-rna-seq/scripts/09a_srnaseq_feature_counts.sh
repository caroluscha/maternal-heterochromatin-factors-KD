#!/bin/bash
# featureCounts of small RNAs
# Organized from: raw/piwi_small_RNA/scripts/processing_data/get_featurecounts.sh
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
saf_gene="${anno_dir}/dmel-all-r6.61_gene.saf" #for genes
saf_rep="${anno_dir}/dmel-all-chromosome-r6.61.fasta_rm.saf" #for repeats
saf_mirna="../../../processed/files/miRNA/dmel_mature_DNA.fasta.saf"

mkdir -p "../processed/counts/featcounts"
out_dir=$(readlink -f "../processed/counts/featcounts")
end_pattern=_23_30bp_filtered.sorted.bam
readarray -t sorted_bam < <(find "${bam_dir}" -maxdepth 1 -type f -name "*${end_pattern}" -printf "%f\n")
readarray -t mirna_bams < <(find "${bam_dir}" -maxdepth 1 -type f -name "*mappedtodmel_mature_DNA.sorted.bam" -printf "%f\n")

for i in ${!sorted_bam[@]}
do
      bam=${bam_dir}/${sorted_bam[$i]}
      mirna_bam=${bam_dir}/${mirna_bams[$i]}
      out=${sorted_bam[$i]/$end_pattern/}

      out_file_gene=${out_dir}/${out}_23_30bp_gene_featcounts.txt #for genes
      out_file_rep=${out_dir}/${out}_23_30bp_plus_strand_repeat_featcounts.txt #for repeats
      out_file_mirna=${out_dir}/${out}_mirna_featcounts.txt

      echo ""
      echo "bam file: "$bam
      echo "repeat saf file: "$saf_rep
      echo "gene saf file: "$saf_gene
      echo "repeat output file: "$out_file_rep
      echo "gene output file: "$out_file_gene

      featureCounts -s 1 -M -O --fraction -F SAF -T 12 -a $saf_rep -o $out_file_rep $bam #for repeats
      #featureCounts -s 0 -F SAF -T 12 -a $saf_gene -o $out_file_gene $bam #for genes
      #featureCounts -s 0 -F SAF -T 12 -a "$saf_mirna" -o "$out_file_mirna" "$mirna_bam"

done

#parallel -j 24 runCounts ::: ${inpt_all[@]}

