#!/bin/bash
# Annotation BEDs for heatmaps
# Organized from: raw/piwi_chip/scripts/processing_data/make_anno_beds4heatmaps_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=make_anno_beds
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

bed_dir=$(readlink -f "../../reference/annotations/feature_beds")
peaks_dir=$(readlink -f "../processed/peaks")

peaks_genotypes=(
Adar_emb_st5_H3K9me3
Add_emb_st5_H3K9me3
Ago2_emb_st5_H3K9me3
Blank_emb_st5_H3K9me3
CG1229_emb_st5_H3K9me3
CG12769_emb_st5_H3K9me3
CG14438_emb_st5_H3K9me3
CG2127_emb_st5_H3K9me3
CanS_emb_st4_H3K9me3
CanS_emb_st5_H3K9me3
Chn_emb_st5_H3K9me3
Crol_emb_st5_H3K9me3
DI_emb_st5_H3K9me3
Fk506_emb_st5_H3K9me3
G9a_emb_st5_H3K9me3
GL00363_emb_st5_H3K9me3
HP1a_emb_st4_H3K9me3
HP1a_emb_st4_H3
HP1a_emb_st5_H3K9me3
Hnf4_emb_st5_H3K9me3
MTA-like_emb_st5_H3K9me3
Orc2_emb_st5_H3K9me3
Su_var_3_9_emb_st5_H3K9me3
TopII_emb_st5_H3K9me3
Trl_emb_st5_H3K9me3
bon_emb_st5_H3K9me3
control_master_emb_st4_H3K9me3
control_master_emb_st5_H3K9me3
egg_emb_st5_H3K9me3
fl_2_emb_st5_H3K9me3
jmu_emb_st5_H3K9me3
nos_emb_st4_H3K9me3
nos_emb_st4_H3
nos_emb_st5_H3K9me3
piwi_emb_st4_H3K9me3
piwi_emb_st4_H3
piwi_emb_st5_H3K9me3
piwi_no_driver_emb_st4_H3K9me3
piwi_no_driver_emb_st5_H3K9me3
)

### Filter peaks for features ###
peak_type="_narrow"
peak_file_suffix="_peaks.narrowPeak"

for i in ${!peaks_genotypes[@]}
do
    geno="${peaks_genotypes[$i]}"
    peak_path="${peaks_dir}/${geno}_narrow/${geno}_narrow_peaks.narrowPeak"

    ## Make TE associated peaks bed
    TE_peaks="${peak_path/_narrow_peaks.narrowPeak/_TE_assc_narrow_peaks.narrowPeak}"
    bedtools intersect -a "${peak_path}" -b "${bed_dir}/dmel-all-chromosome-r6.61.fasta_rm_TE_only.sorted.bed" -u > "${TE_peaks}"

    echo "TE peaks done"

    ## Make satellite associated peaks bed
    satel_peaks="${peak_path/_narrow_peaks.narrowPeak/_satel_assc_narrow_peaks.narrowPeak}"
    bedtools intersect -a "${peak_path}" -b "${TE_peaks}" -v | bedtools intersect -a stdin -b "${bed_dir}/dmel-all-chromosome-r6.61_dmel_Repbase_satel_only.bed" -u > "${satel_peaks}"

    echo "satel peaks done"

    ## Make gene associated peaks bed
    gene_peaks="${peak_path/_narrow_peaks.narrowPeak/_gene_assc_narrow_peaks.narrowPeak}"
    bedtools intersect -a "${peak_path}" -b "${TE_peaks}" "${satel_peaks}" -v | bedtools intersect -a stdin -b "${bed_dir}/dmel-all-r6.61_coding_genes_only.bed" -u > "${gene_peaks}"

    echo "gene peaks done"

    ## Make intergentic associated peaks bed
    intergenic_peaks="${peak_path/_narrow_peaks.narrowPeak/_intergenic_assc_narrow_peaks.narrowPeak}"
    bedtools intersect -a "${peak_path}" -b "${TE_peaks}" "${satel_peaks}" "${gene_peaks}" -v > "${intergenic_peaks}"

    echo "intergenic peaks done"
    echo "all peaks done for $geno"
    echo ""
done

