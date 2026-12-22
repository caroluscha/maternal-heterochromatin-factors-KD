#!/bin/bash
# Alternative featureCounts version
# Organized from: raw/piwi_RNA/scripts/processing_data/subcounts.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=subcounts
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=8:00:00

### usage: runCoverage SORTED.BAM#WINDOWFILE#WINDOWSIZE#WORKINGDIRECTORY#GENOMEDIRECTORY

bam_dir=../processed/mapped
saf_dir=../../reference/annotations
out_dir=../processed/subcounts/mapped
work_dir=..   # NOTE: this script originally pointed at the nasuta TE project
#for bams made from STAR alignments
sorted_bam=($(ls ${bam_dir} | grep _Aligned.sortedByCoord.out.bam | grep -v repeat))
#sorted_bam=($(ls ${bam_dir} | grep sorted.bam | grep -v repeat))
#win_sizes=(1bp 20kb)
#win_size=wholerepeat
j=$((${#sorted_bam[@]}-1))

#for i in $(seq 0 $j)
#do
#      bam=${bam_dir}/${sorted_bam[$i]}
#      win1=${bam//*mappedto/}
#      win2=${win1//.sorted.bam/}
#      out=${bam//.sorted.bam/}
#      saf_gene=${saf_dir}/$(ls $saf_dir | grep $win2 | grep _gene.saf) #for genes
#      saf_rep=${saf_dir}/$(ls $saf_dir | grep $win2 | grep .fasta.out.saf) #for repeats
#      out_file_gene=${out_dir}/${out}_gene_subcounts.txt #for genes
#      out_file_rep=${out_dir}/${out}_repeat_subcounts.txt #for repeats
#      #saf=$(ls ${saf_dir} | grep $win2 | grep _gene.saf)
#      #out_file=${out}_gene_subcounts.txt
#      k=$((${#saf_files[@]}-1))
#      for l in $(seq 0 $k)
#      do
#          saf=${saf_files[$l]}
#          out_end=${saf/*fasta.out_/}
#          out_file=${out}_${out_end/.saf/}_subcounts.txt
#          echo ""
#          echo $win2
#          echo "bam file: "$bam
#          echo "out file: "$out_file
#          echo "saf file: "$saf
	  #featureCounts -p --countReadPairs -M -O --fraction -F SAF -T 12 -a ${saf_dir}/${saf} -o ${out_dir}/${out_file} ${bam_dir}/${bam}

#      done
#done

#parallel -j 24 runCounts ::: ${inpt_all[@]}

for i in $(seq 0 $j)
do
      bam=${bam_dir}/${sorted_bam[$i]}
      win1=${sorted_bam[$i]//*mappedto/}
      #win2=${win1/.sorted.bam/} #hisat2 alignments
      #out=${sorted_bam[$i]/.sorted.bam/} #hisat2 alignments
      win2=${win1/_Aligned.sortedByCoord.out.bam/} #for bams made from STAR alignments
      out=${sorted_bam[$i]/_Aligned.sortedByCoord.out.bam/} #for bams made from STAR alignments
      saf_gene=${saf_dir}/$(ls $saf_dir | grep $win2 | grep _gene.saf) #for genes
      saf_rep=${saf_dir}/$(ls $saf_dir | grep $win2 | grep .fasta.out.saf) #for repeats
      out_file_gene=${out_dir}/${out}_gene_subcounts_star.txt #for genes
      out_file_rep=${out_dir}/${out}_repeat_subcounts_star.txt #for repeats
      echo ""
      echo "bam file: "$bam
      echo "repeat saf file: "$saf_rep
      echo "gene saf file: "$saf_gene
      echo $win1
      echo $win2
      echo "repeat output file: "$out_file_rep
      echo "gene output file: "$out_file_gene

      featureCounts -p --countReadPairs -s 2 -M -O --fraction -F SAF -T 12 -a $saf_rep -o $out_file_rep $bam #for repeats
      featureCounts -p --countReadPairs -s 2 -F SAF -T 12 -a $saf_gene -o $out_file_gene $bam #for genes

done

