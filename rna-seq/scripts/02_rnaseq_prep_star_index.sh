#!/bin/bash
# STAR genome index
# Organized from: raw/piwi_RNA/scripts/processing_data/make_STAR_index_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=star_index
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=24:00:00

#sbatch script to make the indexes for STAR alinger
#geno_file=dmel-all-chromosome-r6.61.fasta
geno_dir=../../reference/te_consensus/dmel_repeats
geno_file=dmel_transposon_sequence_set.fasta

geno_path="$geno_dir/$geno_file"

#gtf_file=dmel-all-r6.61.gtf
#gtf_path="$geno_dir/$gtf_file"

index_dir="$geno_dir/${geno_file}_star_index"

mkdir -p "$index_dir"

STAR \
  --runThreadN 24 \
  --runMode genomeGenerate \
  --genomeDir "$index_dir" \
  --genomeFastaFiles "$geno_path" \
  --genomeSAindexNbases 9 #12 \
  #--sjdbOverhang 149 \
  #--sjdbGTFfile "$gtf_path"

