#!/bin/bash
# Extract reads mapped to the TE consensus sequences from the hybrid BAMs
# Organized from: raw/piwi_chip/scripts/processing_data/extract_mapped_reads_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=extract_reads
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=12
#SBATCH --time=100:00:00

### Directories ###
bam_dir="../processed/mapped"
geno_dir="../../reference/genomes"

geno_bed="dmel_transposon_sequence_set.fasta.wholechr.bed"
geno_path="${geno_dir}/${geno_bed}"
geno_name="${geno_bed%.fasta.wholechr.bed}"
suffix_pat="_mappedtodmel_transposon_sequence_set_dmel-all-chromosome-r6.61_masked_D.miranda_PacBio2.1_hybrid_genome.sorted.bam"

readarray -t sorted_bam< <(find "$bam_dir" -maxdepth 1 -type f -name "*${suffix_pat}" ! -name "*.bai" -printf "%f\n")

for i in ${!sorted_bam[@]}
do
    bam="${sorted_bam[$i]}"
    bam_path="${bam_dir}/${bam}"
    lib="${bam/$suffix_pat}"
    out_bam_path="${bam_dir}/${lib}_mappedto${geno_name}.sorted.bam"

    echo ""
    echo "input bam file: ${bam_path}"
    echo "output bam file: ${out_bam_path}"
    echo "genome bed file: ${geno_path}"

    samtools view -@ 12 -b -F 4 -L "$geno_path" "$bam_path" | samtools sort -@ 4 -o "$out_bam_path"

done