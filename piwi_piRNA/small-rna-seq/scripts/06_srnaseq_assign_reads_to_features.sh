#!/bin/bash
# Assign reads to features
# Organized from: raw/piwi_small_RNA/scripts/processing_data/assign_reads_sbatch.sh
# STATUS: reviewed (Dec 30, 2026)
# Job name:
#SBATCH --job-name=assign_reads
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --ntasks=4
#SBATCH --time=100:00:00

# Run from piwi_piRNA/small-rna-seq/scripts/
# Hierarchical assignment: each read goes to the first feature it overlaps, TE > satellite > coding gene > noncoding gene
# Input:  ../processed/genome_alignments/<lib>_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61.sorted.bed (05)
#         ../../../reference/annotations/feature_beds/ (TE, satellite, coding and noncoding gene BEDs)
# Output: ../processed/genome_alignments/<prefix>.<feature>_assigned.intersect.bed, <prefix>.unassigned.bed (-> 07)

set -euo pipefail

assign_reads_bed=../../../helper_scripts/assign_reads_bed.sh
anno_dir=$(readlink -f ../../../reference/annotations/feature_beds)
bed_dir=$(readlink -f ../processed/genome_alignments)

readarray -t reads_bed_files < <(find "$bed_dir" -maxdepth 1 -type f -name "*_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61.sorted.bed" -printf "%f\n")

TE_anno=dmel-all-chromosome-r6.61.fasta_rm_TE_only.sorted.bed
satel_anno=dmel-all-chromosome-r6.61_dmel_Repbase_satel_only.bed
noncoding_gene_anno=dmel-all-r6.61_noncoding_genes_only.bed
coding_gene_anno=dmel-all-r6.61_coding_genes_only.bed

TE_anno_path="$anno_dir/$TE_anno"
satel_anno_path="$anno_dir/$satel_anno"
coding_gene_anno_path="$anno_dir/$coding_gene_anno"
noncoding_gene_anno_path="$anno_dir/$noncoding_gene_anno"

for i in "${!reads_bed_files[@]}"
do
    reads_bed=${reads_bed_files[$i]}
    reads_bed_path="$bed_dir/$reads_bed"
    prefix=${reads_bed%.sorted.bed}

    echo ""
    echo "reads path: $reads_bed_path"
    echo "TE anno: $TE_anno_path"
    echo "other repeats anno: $satel_anno_path"
    echo "coding gene anno: $coding_gene_anno_path"
    echo "noncoding gene anno: $noncoding_gene_anno_path"
    echo "prefix: $prefix"

    $assign_reads_bed -i "$reads_bed_path" -a "$TE_anno_path" -a "$satel_anno_path" -a "$coding_gene_anno_path" -a "$noncoding_gene_anno_path" \
    -p "$prefix" --outdir "$bed_dir" --labels TE_assigned,satel_assigned,coding_gene_assigned,noncoding_gene_assigned --mode hierarchical

done