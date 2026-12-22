#!/bin/bash
# featureCounts of ChIP/input on TEs and features
# Organized from: raw/piwi_chip/scripts/processing_data/featcounts.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=featcounts
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=12
#SBATCH --time=100:00:00

bam_dir=../processed/mapped
saf_dir=../../reference/annotations
out_dir=../processed/counts/featcounts
work_dir=../processed/chip-seq

readarray -t sorted_bam< <(find "$bam_dir" -maxdepth 1 -type f -name "*_mappedtodmel-all-chromosome-r6.61.sorted.bam" ! -name "*.bai" -printf "%f\n")

for i in ${!sorted_bam[@]}
do
      bam=${bam_dir}/${sorted_bam[$i]}
      #win1=${sorted_bam[$i]//*mappedto/}
      #win2=${win1/.sorted.bam/} #hisat2 alignments
      #out=${sorted_bam[$i]/.sorted.bam/} #hisat2 alignments
      #win2=${win1/_Aligned.sortedByCoord.out.bam/} #for bams made from STAR alignments

      out=${sorted_bam[$i]/_mappedtodmel-all-chromosome-r6.61.sorted.bam/}
      saf_gene="${saf_dir}/dmel-all-r6.61_gene.saf" #$(ls $saf_dir | grep $win2 | grep _gene.saf) #for genes
      saf_rep="${saf_dir}/dmel-all-chromosome-r6.61.fasta_rm.saf" #$(ls $saf_dir | grep $win2 | grep .fasta.out.saf) #for repeats

      out_file_gene=${out_dir}/${out}_mappedtodmel-all-chromosome-r6.61_featcounts_gene_chip.txt #for genes
      out_file_rep=${out_dir}/${out}_mappedtodmel-all-chromosome-r6.61_featcounts_repeat_chip.txt #for repeats

      echo ""
      echo "bam file: "$bam
      echo "repeat saf file: "$saf_rep
      echo "gene saf file: "$saf_gene
      #echo $win1
      #echo $win2
      echo "repeat output file: "$out_file_rep
      echo "gene output file: "$out_file_gene
      echo "TE consensus output file: $out_file_TEcon"

      featureCounts -p --countReadPairs -s 0 -M -O --fraction -F SAF -T 12 -a $saf_rep -o $out_file_rep $bam #for repeats
      featureCounts -p --countReadPairs -s 0 -F SAF -T 12 -a $saf_gene -o $out_file_gene $bam #for genes

done

### for TE consensus mapping ###

# readarray -t sorted_bam_TEcon< <(find "$bam_dir" -maxdepth 1 -type f -name "*_mappedtodmel_transposon_sequence_set_dmel-all-chromosome-r6.61_masked_*_hybrid_genome.sorted.bam" ! -name "*.bai" -printf "%f\n")

# for i in ${!sorted_bam_TEcon[@]}
# do
#       bam_TEcon=${bam_dir}/${sorted_bam_TEcon[$i]}
#       out=${sorted_bam_TEcon[$i]%_mappedtodmel_transposon_sequence_set_dmel-all-chromosome-r6.61_*_hybrid_genome.sorted.bam}
#       saf_TEcon="${saf_dir}/dmel_transposon_sequence_set.saf"
#       out_file_TEcon=${out_dir}/${out}_mappedtodmel_transposon_sequence_set_featcounts_TEcon_chip.txt
#       echo ""
#       echo "bam file: "$bam_TEcon
#       echo "TE consensus saf file: "$saf_TEcon
#       #echo $win1
#       #echo $win2
#       echo "TE consensus output file: $out_file_TEcon"
#       featureCounts -p -s 0 -M --fraction -F SAF -T 12 -a $saf_TEcon -o $out_file_TEcon $bam_TEcon

# done

