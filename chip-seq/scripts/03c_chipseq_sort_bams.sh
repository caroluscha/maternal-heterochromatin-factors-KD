#!/bin/bash
# Sort alignments
# Organized from: raw/piwi_chip/scripts/processing_data/runSort_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=map
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=100:00:00

mapped_dir=$(readlink -f "../processed/mapped")
readarray -t files< <(find "${mapped_dir}" -maxdepth 1 -type f -name "*_mappedtodmel_transposon_sequence_set.sam" -printf "%p\n")
echo ${files[@]}
for i in ${!files[@]}
do
    file=${files[$i]}
    inpt=${file}#${work_dir}
    echo $inpt
    echo $file
    echo $work_dir
    runSort $inpt

    #samtools sort -T ${prefix} -O bam -@ 6 -o ${out_bam} $sam
done

