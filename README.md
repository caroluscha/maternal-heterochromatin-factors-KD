# maternal-heterochromatin-factors-KD

Analysis code for two papers on how maternally supplied factors set up heterochromatin in early *Drosophila melanogaster* embryos:

> **Novel maternal factors that establish heterochromatin across the repetitive genome in *Drosophila* embryos.** *bioRxiv* (2026). https://doi.org/10.64898/2026.12.20.775645
> Code in `maternal_factors_screen/`

> **Maternal piRNAs guide heterochromatin assembly at transposable elements in early *Drosophila* embryos.** *bioRxiv* (2026). https://doi.org/10.64898/2026.12.22.776125
> Code in `piwi_piRNA/`

The screen paper knocks down candidate maternal factors in the germline (*nos-GAL4* > RNAi) and profiles H3K9me3 in stage 4 and stage 5 embryos. The piwi paper knocks down *piwi* the same way and combines H3K9me3 / H3 ChIP-seq, RNA-seq and small RNA-seq from ovaries, unfertilized eggs and staged embryos.

| Data | Paper | What it measures |
|---|---|---|
| ChIP-seq | both | H3K9me3 (and H3) across the genome, at TE families and at peaks |
| RNA-seq | piwi | gene and TE expression in ovaries and staged embryos |
| small RNA-seq | piwi | piRNAs in ovaries and unfertilized eggs |

This repo is the code for these two bioRxiv papers. Figure and table numbers follow the papers.

This repo is a record of the methods and code. Raw reads, alignments, genomes and large annotation files are not included (see [Data](#data) and [Reference files to add](#reference-files-to-add)).

## Repository layout

```
maternal_heterochromatin_factors_KD/
├── reference/                     shared by both papers
│   ├── genomes/                   genome FASTAs, windows and indexes (not tracked; supply your own)
│   ├── annotations/               gene, repeat and TE annotations; feature_beds/ and feat_density/ are made by setup
│   ├── metadata/                  sample sheets (ChIP-seq, RNA-seq, small RNA-seq)
│   ├── tables/                    tables made by the pipelines; read by the figure scripts
│   └── scripts/setup/             00–13: build the reference files
├── helper_scripts/                called by pipeline steps (enrichment, median coverage, SAM splitting, read assignment)
├── maternal_factors_screen/
│   ├── chip-seq/                  data/raw_reads, processed/, scripts/ 01–14
│   ├── figures/                   one script per figure
│   └── plots/                     figure outputs
└── piwi_piRNA/
    ├── chip-seq/                  data/raw_reads, processed/, scripts/ 01–15
    ├── rna-seq/                   data/raw_reads, processed/, scripts/ 01–07
    ├── small-rna-seq/             data/raw_reads, processed/, scripts/ 01–12
    ├── integrative/               01–02: tables that combine the data types
    ├── figures/                   one script per figure or table
    └── plots/                     figure and table outputs
```

Each data type uses the same `processed/` scheme: `trimmed_reads/`, `genome_alignments/`, `genome_coverage/<window>/`, `featcounts/`, then data-specific folders (`enrich/`, `peaks/`, `CPM/`, `read_length_distribution/`, …). Scripts create these folders when they run.

## Running the analysis

All paths are relative, so run each script from its own folder (for example `cd piwi_piRNA/chip-seq/scripts`). The shell scripts have SLURM headers but can also be run with `bash`.

1. **Reference setup**: add the files listed under [Reference files to add](#reference-files-to-add), then run `reference/scripts/setup/` 00–13 in order (09 is Python; `python3 09_parse_TE_consensus_gff.py`).
   - 00: hybrid D. melanogaster + spike-in genomes, `.fai` indexes, genome windows (100 kb, 20 kb, 10 kb, 1 kb)
   - 01, 01b, 02: exon, gene and protein-coding / noncoding gene BEDs; RepeatMasker repeats and TEs as BED
   - 03–07: featureCounts SAFs, TE list, TE consensus SAF, per-family TE BEDs, satellite and simple-repeat BEDs
   - 08: fraction of each genome window covered by exons, repeats, satellites and each TE family
   - 09: TE consensus GFF with TE names (and a length check against the TE list)
   - 10–13: STAR index, microRNA SAF, RepeatMasker parse with TE consensus coordinates, Bowtie indexes
2. **Pipelines**: put raw reads in each `<data type>/data/raw_reads/` and run the numbered scripts in order.
   - **ChIP-seq (both papers)**: trimming, mapping to a D. melanogaster + spike-in hybrid genome, splitting reads by genome, window and TE family coverage, median coverage, enrichment over input (window, TE family and 1 bp bigWig), replicate averages, MACS3 peaks, peaks split by feature, peaks per TE family, deepTools matrices for the heatmaps, peak overlaps. Enrichment is normalized to each library's D. melanogaster autosomal median coverage.
     - piwi only: control master peak sets (09b), peaks on the TE consensus (14a–b), TE copy number from input DNA (15).
   - **RNA-seq (piwi)**: trimming, STAR mapping, featureCounts (genes and repeats, reverse strand), TPM (06a), DESeq2 between genotypes (07a) and between embryo stages (07b).
   - **small RNA-seq (piwi)**: trimming, Bowtie mapping (microRNA → ncRNA → TE consensus / genome), 23–30 nt piRNAs, read assignment to features, read length histograms, piRNA counts (unstranded, plus and minus strand) on the genome and the TE consensus, stable microRNA selection for normalization (geNorm), relative abundance, DESeq2.
   - **Integrative (piwi)**: TE master table (01; piRNA, H3K9me3, peaks, copy number, length per TE family) and DE gene lists (02).
3. **Figures and tables**: run the scripts in each paper's `figures/` folder from that folder. Plots go to that paper's `plots/`.

## Figures: screen paper (`maternal_factors_screen/figures/`)

| Figure | Script | Main inputs (made by) |
|---|---|---|
| 1A | `Figure1A_H3K9me3_genome_wide_controls_st4_st5.R` | 20 kb enrichment (ChIP 08a), feature density (setup 08) |
| 1B, 1C | `Figure1B_st4_peaks_controls_heatmap.R`, `Figure1C_st5_peaks_controls_heatmap.R` | deepTools matrices (ChIP 13) |
| 2D–E | `Figure2DE_screen_clusters_gene_repeat_density_box.R` | window clusters (`mel.chip.anova.cluster.bed`), 10 kb exon and repeat density (setup 08) |
| 3A | `Figure3A_H3K9me3_genome_wide_knockdowns_st5.R` | 20 kb enrichment (ChIP 08a), feature density (setup 08) |
| 3B | `Figure3B_TE_H3K9me3_enrichment_heatmap.R` | TE family enrichment (ChIP 08a) |
| 4A | `Figure4A_st5_peaks_knockdowns_heatmap.R` | deepTools matrices (ChIP 13) |
| 4B | `Figure4B_peak_counts_by_feature_bar.R` | peaks by feature (ChIP 11), TE family peak counts (ChIP 12c) |
| 4C | `Figure4C_peak_width_box.R` | peaks (ChIP 10) |
| S1, S2 | `FigureS1_replicate_enrich_correlation_by_cluster.R`, `FigureS2_replicate_enrich_by_cluster_heatmap.R` | 10 kb enrichment per library (ChIP 07a), window clusters |
| S3–S4 | `FigureS3_S4_chip_input_coverage_by_cluster_box.R` | 10 kb coverage (ChIP 04), window clusters |
| S5 | `FigureS5_st5_peaks_controls_knockdowns_metagene.R` | deepTools matrices (ChIP 13) |
| S6 | `FigureS6_nos_vs_knockdown_st5_peaks_overlap_venn.R` | peak overlaps (ChIP 14) |

## Figures: piwi paper (`piwi_piRNA/figures/`)

| Figure | Script | Main inputs (made by) |
|---|---|---|
| 1A, 1B | `Figure1A_H3K9me3_genome_wide_st4.R`, `Figure1B_H3K9me3_genome_wide_st5.R` | 20 kb enrichment (ChIP 08a), feature density (setup 08) |
| 1C, 1D, 2A, 2B | `Figure1C_*`, `Figure1D_*`, `Figure2A_*`, `Figure2B_*_heatmap.R` | deepTools matrices (ChIP 12) |
| 2C | `Figure2C_peak_counts_by_feature_bar.R` | peaks by feature (ChIP 10), TE family peak counts (ChIP 11c) |
| 2D–F | `Figure2DEF_peak_overlap_venn.R` | peak overlaps (ChIP 13) |
| 3A | `Figure3A_TE_peaks_piRNA_bar.R` | TE master table (integrative 01) |
| 3B | `Figure3B_ovary_egg_piRNA_dot.R` | piRNA abundance (small RNA 11a) |
| 3C, S8A | `Figure3C_piRNA_volcano_egg.R`, `FigureS8A_piRNA_volcano_ovary.R` | piRNA DESeq2 (small RNA 12) |
| 3D, S8B | `Figure3D_*_egg.R`, `FigureS8B_*_ovary.R` | piRNA DESeq2, TE master table |
| 3E, S8C, S9, S10 | `Figure3E_*`, `FigureS8C_*`, `FigureS9_*`, `FigureS10_*.R` | TE master table |
| 3F, 3G | `Figure3F_*`, `Figure3G_*_on_TE_consensus.R` | peaks on the TE consensus (ChIP 14b), 1 bp piRNA coverage (small RNA 11b), TE consensus GFF (setup 09) |
| 4A | `Figure4A_TE_RNA_trajectory.R` | TE TPM (RNA-seq 06a) |
| 4B, 4C | `Figure4B_TE_diff_express_volcano.R`, `Figure4C_TE_ovary_vs_st2_3_dot.R` | DESeq2 (RNA-seq 07a), TE TPM |
| 4D | `Figure4D_zygotic_maternal_TE_changes_box.R` | stage DESeq2 (RNA-seq 07b), zygotic and maternal-decay gene lists |
| 4E, S1 | `Figure4E_gene_diff_express_maternal_decay_volcano.R`, `FigureS1_gene_diff_express_volcano.R` | DESeq2 (RNA-seq 07a) |
| S2 | `FigureS2_TE_H3K9me3_enrichment_heatmap.R` | TE family enrichment (ChIP 08a) |
| S3 | `FigureS3_H3_genome_wide_st4.R` | 20 kb H3 enrichment (ChIP 08a) |
| S4–S6 | `FigureS4_*`, `FigureS5_*`, `FigureS6_*_heatmap.R` | deepTools matrices (ChIP 12) |
| S7 | `FigureS7_TE_piRNA_heatmap.R` | TE consensus piRNA abundance (small RNA 11a) |
| S11, S12 | `FigureS11_partial_regression_DNA_coverage.R`, `FigureS12_partial_regression_annotated_TE_length.R` | TE master table |
| S13 | `FigureS13_piRNA_FC_vs_st4_peak_FC.R` | TE master table, piRNA DESeq2 |
| S14 | `FigureS14_st5_H3K9me3_knockdown_vs_control_dot.R` | TE master table |
| S15 | `FigureS15_small_RNA_size_distribution.R` | read length histograms (small RNA 07) |
| S16 | `FigureS16_piRNA_FC_abundance_strips.R` | piRNA DESeq2, TE master table |
| S17 | `FigureS17_TE_RNA_heatmap.R` | TE TPM (RNA-seq 06a) |
| S18–S21 | `FigureS18_*`–`FigureS21_*_volcano.R` | stage DESeq2 (RNA-seq 07b); zygotic and maternal-decay gene lists for S20–S21 |
| S22 | `FigureS22_GO_enrichment_dot.R` | DE gene lists (integrative 02) |
| Table S1 | `TableS1_piwi_knockdown_DESeq2.R` | DESeq2 (RNA-seq 07a) |
| Table S2 | `TableS2_TE_families_fewer_piRNAs.R` | piRNA DESeq2 (small RNA 12), TE master table |

## Reference files to add

Put these in `reference/` before running setup (FlyBase release r6.61 unless noted):

| File | Folder | Source |
|---|---|---|
| `dmel-all-chromosome-r6.61.fasta` | `genomes/` | FlyBase genome |
| D. miranda and D. albomicans genomes (ChIP spike-ins) | `genomes/` | genome assemblies used for the spike-in chromatin |
| `dmel-all-CDS-r6.61.fasta` | `genomes/` | FlyBase CDS (protein-coding gene IDs) |
| `dmel-all-r6.61.gff`, `dmel-all-r6.61.gtf` | `annotations/` | FlyBase gene annotation |
| `dmel_transposon_sequence_set.fasta`, `transposon_sequence_set.gff` | `annotations/` | FlyBase TE consensus sequences and annotation |
| `dmel_mature_DNA.fasta` | `annotations/` | mature microRNA sequences (DNA) |
| `dmel-all-ncRNA-r6.54_nomiRNA.fasta` | `annotations/` | FlyBase ncRNA (r6.54) with microRNAs removed |
| `dmel-all-chromosome-r6.61.fasta.out` | `annotations/` | RepeatMasker run on the genome with the FlyBase TE consensus library |
| `dmel-all-chromosome-r6.61_dmel_Repbase_19.06_DM_7-8-16.RM/dmel-all-chromosome-r6.61.fasta.out.gff` | `annotations/` | RepeatMasker run with the Repbase 19.06 D. melanogaster library |
| `dmel_satel_list.txt`, `dmel_simp_rep_list.txt` | `annotations/` | Repbase names counted as satellites and simple repeats |
| ZGA gene lists (`st4_ZGA_minor_upregulated_early_genes.txt`, `st4_ZGA_minor_upregulated_late_genes.txt`, `st5_ZGA_major_upregulated_genes.txt`) and `maternal_decay_only_gene_list.txt` | `tables/` | published minor / major zygotic and maternal-decay gene sets |

## Software

- **Command line:** Trim Galore, BWA, Bowtie (v1), STAR, SAMtools, BEDTools, BEDOPS (`gff2bed`), deepTools (`bamCoverage`, `bigwigAverage`, `computeMatrix`), MACS3, featureCounts (Subread), RepeatMasker, GNU parallel, Perl, Python 3
- **R packages:** data.table, dplyr, ggplot2, patchwork, cowplot, gridExtra, ggrepel, ComplexHeatmap, circlize, magick, VennDiagram, psych, optparse, DESeq2, ctrlGene, clusterProfiler, org.Dm.eg.db

## Data

Sequencing data for both papers: NCBI BioProject [PRJNA1536651](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1536651) (not yet public). Sample IDs for each library are in `reference/metadata/`.

## Contact

Carolus Chan: carolus.l.chan@gmail.com
