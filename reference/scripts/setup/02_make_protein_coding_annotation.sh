#!/bin/bash
# Protein-coding and noncoding gene annotation (gene BEDs and exon BEDs)
# Organized from: raw/scripts/processing_data/make_protein_code_anno_dmel.sh
# STATUS: reviewed (Dec 30, 2026)
# Job name:
#SBATCH --job-name=make_anno
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

# Run from reference/scripts/setup/
# Input:  ../../genomes/dmel-all-CDS-r6.61.fasta (FlyBase; parent= gives the protein-coding FBgn IDs)
#         ../../annotations/dmel-all-r6.61.gff (FlyBase r6.61, full GFF3)
# Output: ../../annotations/dmel_protein_coding_genes_ids.txt
#         ../../annotations/feature_beds/dmel-all-r6.61_coding_genes_only.bed    -> ChIP feature split, RNA-seq 06a, small RNA 06, integrative 02, Fig 4E, S1, S20-S22
#         ../../annotations/feature_beds/dmel-all-r6.61_noncoding_genes_only.bed -> small RNA 06
#         ../../annotations/dmel-all-r6.61_coding_genes_exons_only.bed / _noncoding_genes_exons_only.bed
#           (exons of coding / noncoding genes; the window gene track in setup 08 uses all exons from setup 01,
#            so TE sequence inside introns is not counted as gene)
# gff2bed is from BEDOPS

set -euo pipefail

anno_dir=$(readlink -f ../../annotations)
bed_dir="$anno_dir/feature_beds"
mkdir -p "$bed_dir"

coding_list_file="dmel_protein_coding_genes_ids.txt"
coding_genes_list_path="$anno_dir/$coding_list_file"

# Make FBgn IDs list for protein coding genes
CDS_fasta=$(readlink -f ../../genomes/dmel-all-CDS-r6.61.fasta)
grep "^>" "$CDS_fasta" | sed -E 's/.*parent=([^,]+).*/\1/' | sort -u > "$coding_genes_list_path"

#full gff3 file for dmel 6.61
gff=dmel-all-r6.61.gff
gff_path="$anno_dir/$gff"

out_bed="dmel-all-r6.61_coding_genes_only.bed"
non_code_out_bed="dmel-all-r6.61_noncoding_genes_only.bed"
out_exon_bed="dmel-all-r6.61_coding_genes_exons_only.bed"
non_code_out_exon_bed="dmel-all-r6.61_noncoding_genes_exons_only.bed"

### Gene BEDs: gene lines, split by whether the gene ID is protein coding ###
awk -F'\t' 'NR==FNR { keep[$1]=1; next }
  $3=="gene" && match($9,/ID=([^;]+)/,m) && (m[1] in keep)' \
  "$coding_genes_list_path" "$gff_path" \
  | gff2bed > "$bed_dir/$out_bed"

awk -F'\t' 'NR==FNR { keep[$1]=1; next }
  $3=="gene" && match($9,/ID=([^;]+)/,m) && !(m[1] in keep)' \
  "$coding_genes_list_path" "$gff_path" \
  | gff2bed > "$bed_dir/$non_code_out_bed"

### Exon BEDs: exon lines only have Parent=<transcript>, so map transcripts to genes first ###
# an exon is coding if any of its parent transcripts belongs to a protein-coding gene
tx2gene_path="$anno_dir/dmel-all-r6.61_transcript_to_gene.txt"
awk -F'\t' '$9 ~ /^ID=FBtr/ && match($9,/ID=(FBtr[0-9]+)/,a) && match($9,/Parent=(FBgn[0-9]+)/,b) {print a[1]"\t"b[1]}' \
  "$gff_path" > "$tx2gene_path"

for coding in 1 0
do
  if [ "$coding" -eq 1 ]; then exon_out="$anno_dir/$out_exon_bed"; else exon_out="$anno_dir/$non_code_out_exon_bed"; fi
  awk -F'\t' -v want="$coding" 'FILENAME==ARGV[1] { keep[$1]=1; next }
    FILENAME==ARGV[2] { tx2gene[$1]=$2; next }
    $3=="exon" && match($9,/Parent=([^;]+)/,m) {
      n=split(m[1],p,","); cod=0
      for (i=1;i<=n;i++) if ((p[i] in tx2gene) && (tx2gene[p[i]] in keep)) cod=1
      if (cod==want) print
    }' \
    "$coding_genes_list_path" "$tx2gene_path" "$gff_path" \
    | gff2bed > "$exon_out"
done
