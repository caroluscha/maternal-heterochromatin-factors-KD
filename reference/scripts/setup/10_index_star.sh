#!/bin/bash
# STAR genome index
# Organized from: raw/piwi_RNA/scripts/processing_data/make_STAR_index_sbatch.sh
# STATUS: reviewed (Dec 30, 2026)
# Job name:
#SBATCH --job-name=star_index
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=24:00:00

# Run from reference/scripts/setup/
# STAR index of the D. melanogaster genome with the gene annotation (splice junctions), for RNA-seq 02
# Input:  ../../genomes/dmel-all-chromosome-r6.61.fasta, ../../annotations/dmel-all-r6.61.gtf
# Output: ../../genomes/dmel-all-chromosome-r6.61.fasta_star_index/

set -euo pipefail

geno_dir=../../genomes
geno_file=dmel-all-chromosome-r6.61.fasta
geno_path="$geno_dir/$geno_file"

gtf_file=dmel-all-r6.61.gtf
gtf_path="../../annotations/$gtf_file"

index_dir="$geno_dir/${geno_file}_star_index"

mkdir -p "$index_dir"

STAR \
  --runThreadN 24 \
  --runMode genomeGenerate \
  --genomeDir "$index_dir" \
  --genomeFastaFiles "$geno_path" \
  --genomeSAindexNbases 12 \
  --sjdbOverhang 149 \
  --sjdbGTFfile "$gtf_path"
