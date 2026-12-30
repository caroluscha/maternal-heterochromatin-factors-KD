#!/bin/bash
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
set -euo pipefail
# Hybrid genomes, .fai indexes and window BEDs for ChIP-seq (both papers), small RNA and the other setup scripts
# Run from reference/scripts/setup/ before the other setup scripts
# Inputs:  ../../genomes/<genome>.fasta for D. melanogaster and both spike-ins
# Outputs: ../../genomes/dmel-all-chromosome-r6.61_<spike>_hybrid_genome.fasta   ChIP-seq 02 (bwa index built there)
#          ../../genomes/<genome>.fasta.fai                                      ChIP-seq 03, 04
#          ../../genomes/<genome>.fasta.<win>.bed (100kb, 20kb, 10kb, 1kb)       ChIP-seq 04, setup 08
#          ../../annotations/dmel_transposon_sequence_set.fasta.fai, dmel_mature_DNA.fasta.fai   setup 04, 05, 11; small RNA 09c-12
#          ../../annotations/dmel_transposon_sequence_set.fasta.1bp.stranded.bed (1bp windows along each TE consensus, + strand) -> small RNA 09c
# Windows are made from the .fai (bedtools makewindows), so they follow .fai order as bedtools coverage -sorted needs

geno_dir="../../genomes"
DMEL_GENOME="dmel-all-chromosome-r6.61"
SPIKE_GENOMES=(D.miranda_PacBio2.1 dalbomicans_03)
WIN_SIZES=(100000 20000 10000 1000)
WIN_LABELS=(100kb 20kb 10kb 1kb)

for genome in "$DMEL_GENOME" "${SPIKE_GENOMES[@]}"; do
    if [[ ! -f "${geno_dir}/${genome}.fasta" ]]; then echo "ERROR: missing ${geno_dir}/${genome}.fasta" >&2; exit 1; fi
done

# Hybrid genomes: D. mel followed by the spike-in
for spike in "${SPIKE_GENOMES[@]}"; do
    hybrid_path="${geno_dir}/${DMEL_GENOME}_${spike}_hybrid_genome.fasta"
    if [[ -s "$hybrid_path" ]]; then echo "[skip] exists: $hybrid_path"; continue; fi
    echo "Making hybrid genome: $hybrid_path"
    cat "${geno_dir}/${DMEL_GENOME}.fasta" "${geno_dir}/${spike}.fasta" > "$hybrid_path"
done

# .fai indexes and window BEDs for each genome
for genome in "$DMEL_GENOME" "${SPIKE_GENOMES[@]}"; do
    fasta="${geno_dir}/${genome}.fasta"
    if [[ ! -s "${fasta}.fai" ]]; then
        echo "samtools faidx $fasta"
        samtools faidx "$fasta"
    fi
    for k in "${!WIN_SIZES[@]}"; do
        win_bed="${fasta}.${WIN_LABELS[$k]}.bed"
        bedtools makewindows -g "${fasta}.fai" -w "${WIN_SIZES[$k]}" > "$win_bed"
        echo "Made $win_bed"
    done
done
# TE consensus and mature miRNA FASTAs (in ../../annotations/): .fai indexes
anno_dir="../../annotations"
for fasta in "${anno_dir}/dmel_transposon_sequence_set.fasta" "${anno_dir}/dmel_mature_DNA.fasta"; do
    if [[ ! -f "$fasta" ]]; then echo "ERROR: missing $fasta" >&2; exit 1; fi
    if [[ ! -s "${fasta}.fai" ]]; then
        echo "samtools faidx $fasta"
        samtools faidx "$fasta"
    fi
done

# 1bp windows along each TE consensus, + strand (BED6), in .fai order, for strand-specific coverage (bedtools coverage -s / -S)
te_fai="${anno_dir}/dmel_transposon_sequence_set.fasta.fai"
awk -v OFS='\t' '{for (i = 0; i < $2; i++) print $1, i, i + 1, ".", 0, "+"}' "$te_fai" > "${anno_dir}/dmel_transposon_sequence_set.fasta.1bp.stranded.bed"
echo "Made ${anno_dir}/dmel_transposon_sequence_set.fasta.1bp.stranded.bed"

echo "Hybrid genomes, .fai files and window BEDs made!"
