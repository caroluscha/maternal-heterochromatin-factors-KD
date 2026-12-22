#!/bin/bash
# Protein-coding gene annotation
# Organized from: raw/scripts/processing_data/make_protein_code_anno_dmel.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=make_anno
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

anno_dir=$(readlink -f ../../reference/annotations)
coding_list_file="dmel_protein_coding_genes_ids.txt"

coding_genes_list_path="$anno_dir/$coding_list_file"

# Make FBgn IDs list for protein coding genes
CDS_fasta=$(readlink -f ../../../files/genomes/dmel-all-CDS-r6.61.fasta)
grep "^>" "$CDS_fasta" | sed -E 's/.*parent=([^,]+).*/\1/' | sort -u > "$coding_genes_list_path"

#full gff3 file for dmel 6.61
gff=dmel-all-r6.61.gff
gff_path="$anno_dir/$gff"

out_bed="dmel-all-r6.61_coding_genes_exons_only.bed"
non_code_out_bed="dmel-all-r6.61_noncoding_genes_exons_only.bed"

outs_bed_path="$anno_dir/$out_bed"
out_nc_bed_path="$anno_dir/$non_code_out_bed"

awk -F'\t' 'NR==FNR { keep[$1]=1; next }
  $3=="exon" && match($9,/ID=([^;]+)/,m) && (m[1] in keep)' \
  "$coding_genes_list_path" "$gff_path" \
  | gff2bed > "$outs_bed_path"

awk -F'\t' 'NR==FNR { keep[$1]=1; next }
  $3=="exon" && match($9,/ID=([^;]+)/,m) && !(m[1] in keep)' \
  "$coding_genes_list_path" "$gff_path" \
  | gff2bed > "$out_nc_bed_path"

