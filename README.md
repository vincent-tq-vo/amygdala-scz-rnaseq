# Postmortem amygdala RNA-seq in schizophrenia: analysis code

Code for: Vo, V. *Decreased KCNAB1, HAPLN1 and clustered protocadherin expression in the postmortem amygdala in schizophrenia* (manuscript in preparation).

All analyses were run in R 4.6.1 on macOS. Package versions are given in Methods 2.2 and Supplementary Table S26 of the manuscript, and each figure script and the primary analysis script save a `sessionInfo` file next to their output.

## 1. Install the R packages

```r
install.packages(c("ggplot2", "dplyr", "readxl", "ggrepel", "patchwork", "magick", "data.table",
                   "scales", "RColorBrewer", "pheatmap", "jsonlite", "igraph", "lme4", "lmerTest", "ashr",
                   "remotes", "BiocManager"))
BiocManager::install(c("DESeq2", "tximport", "apeglm", "clusterProfiler", "enrichplot", "org.Hs.eg.db",
                       "AnnotationDbi", "rtracklayer", "SingleCellExperiment"))
remotes::install_github("xuranw/MuSiC")   # only for the exploratory deconvolution in script 07
```

## 2. Get the data

| Data | Source | Put it here |
|---|---|---|
| Bulk amygdala RNA-seq, 46 samples (27 analyzed) | NCBI SRA, BioProject [PRJNA379666](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA379666) (Chang et al., 2017) | quantified with Salmon (Section 3) |
| GENCODE release 50: `gencode.v50.transcripts.fa`, `gencode.v50.annotation.gtf`, `gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz` | [gencodegenes.org](https://www.gencodegenes.org) (human, release 50) | `~/Desktop/` |
| Donor metadata (Chang et al., 2017, Supplementary Table S1) | downloaded automatically by script 01 | `~/Desktop/CSVs/Chang2017_TableS1.xlsx` |
| Single-nucleus amygdala data `SCE_AMY-n5_tran-etal.rda` (Tran et al., 2021) | downloaded automatically by the scripts that use it ([source](https://github.com/LieberInstitute/10xPilot_snRNAseq-human)) | `~/SCE_AMY-n5_tran-etal.rda` |
| BrainSpan "RNA-Seq Gencode v10 summarized to genes" (`expression_matrix.csv`, `rows_metadata.csv`, `columns_metadata.csv`) | [brainspan.org](https://www.brainspan.org) → Download | unzipped to `~/Desktop/CSVs/genes_matrix_csv/` |
| Zhang et al. (2026) `Table_S1.xlsx` | supplementary zip `sbae193_suppl_supplementary_figures_s1-s5_tables_s1-s4.zip` of doi: 10.1093/schbul/sbae193 | Desktop or Downloads |
| Carlyle et al. (2017) `41593_2017_11_MOESM8_ESM.xlsx` (Table 6a) and the file with Supplementary Table 1 (`41593_2017_11_MOESM3_ESM.*`) | supplementary information of doi: 10.1038/s41593-017-0011-2 | Desktop or Downloads |
| `All_Tables.xlsx` (supplementary tables of this manuscript) | supplementary material of the article | Desktop or Downloads (scripts 26 and 27 only) |

## 3. Quantify the reads (Galaxy, not R)

Reads were quantified on the Galaxy public server ([usegalaxy.org](https://usegalaxy.org)), Methods 2.2:

1. **Faster Download and Extract Reads in FASTQ** (fasterq-dump, SRA Toolkit 3.1.1; wrapper 3.1.1+galaxy1) for all 46 runs of PRJNA379666 (SRR5361428–SRR5361473), paired-end. The main analyses use 27 of them; script 14 uses all 46.
2. **Salmon quant** (Salmon 1.10.1; wrapper 1.10.1+galaxy4) on the resulting paired collection, with an index built from `gencode.v50.transcripts.fa` (k-mer length 31, no decoys), library type detected automatically, and sequence-specific and GC bias correction off. Reads were not trimmed.
3. Download the Salmon `quant` output collection. The scripts expect one file per run, named `SRR5361428.tabular` (or `SRR5361428:.tabular`), in
   `~/Desktop/Salmon quant on collection 88: transcript quantification/`.
   If your folder has a different name, change `base_path` at the top of each script.

## 4. Run the scripts

Run each script in a fresh R session. Script 01 must run first and script 02 second; the others can run in any order after that. Each script prints its key numbers next to the values reported in the manuscript, for example `padj < 0.05: 2790 (reported: 2790)`.

### `analysis/`

| Script | What it does | Output folder | Manuscript |
|---|---|---|---|
| `01_cohort_selection_and_setup.R` | Selects the analyzed donors (46 → 28 → 27); builds `tx2gene.csv` from the GENCODE GTF and `covariates_n27.csv` | `~/Desktop/`, `~/Desktop/CSVs/` | Methods 2.1–2.2, Table 1, Supplementary Table S6 |
| `02_primary_differential_expression.R` | Primary DESeq2 model; all tested genes, padj < 0.05 and strict gene tables; 20-gene selection; principal components vs pH and PMI; WNT pathway test; genome-wide effect of pH, PMI and drug-related-death adjustment | `~/Desktop/Primary_analysis/` | Methods 2.3, Sections 3.1–3.3, Table 2, Supplementary Tables S5, S8–S10, S15, S17 |
| `03_qc_outlier_28_vs_27.R` | Primary analysis with and without the excluded sample (SRR5361461) | `~/Desktop/Paper_CSVs/outlier_check/` | Methods 2.3, Section 3.3, Table 3 (n = 28) |
| `04_qc_panel_10_measures.R` | Ten quality-control measures for all 28 samples (robust z-scores) | `~/Desktop/Paper_CSVs/outlier_check/` | Methods 2.3, Supplementary Table S1, Supplementary Figure S2A |
| `05_gene_selection_27_vs_28.R` | Re-applies the 20-gene selection with 28 samples | `~/Desktop/Paper_CSVs/outlier_check/` | Section 3.3 |
| `06_sample_exclusion_n26.R` | Re-runs the analysis with SRR5361465 also excluded (n = 26) | `~/Desktop/Paper_CSVs/outlier_check/` | Section 3.3, Table 3 (n = 26) |
| `07_gene_type_enrichment_pathways.R` | Protein-coding filter; KEGG and GO enrichment against the tested genes; neuronal-pathway binomial tests; age + pH + PMI model; apeglm. Also an exploratory MuSiC deconvolution that is not reported in the manuscript | `~/Desktop/Sensitivity_analyses/` | Methods 2.3–2.5, Figure 1D, Supplementary Tables S11–S14 |
| `08_blood_and_marker_scores.R` | Blood score and cell-type marker scores by group; blood- and marker-adjusted models | `~/Desktop/Sensitivity_analyses/` | Methods 2.4, Section 3.3, Table 3 |
| `09_robustness_rescoring_and_artifacts.R` | Scores the 20 genes in the six covariate models with the prespecified criteria; count-distribution checks | `~/Desktop/Sensitivity_analyses/` | Methods 2.4, Table 3, Supplementary Tables S3 and S16 |
| `10_FOXH1_CD160_donor_check.R` | High-expressing donors for *FOXH1* and *CD160*; overlapping genes | `~/Desktop/Sensitivity_analyses/` | Methods 2.4, Section 3.5, Supplementary Table S3 |
| `11_overlap_and_donor_consistency.R` | *FOXH1*/*KIFC2* overlap; donors below the control median and the lowest control value for the four robust decreased genes | `~/Desktop/Sensitivity_analyses/` | Sections 3.3 and 3.5 |
| `12_blood_adjusted_GO.R` | GO enrichment after adjustment for the blood score | `~/Desktop/Sensitivity_analyses/` | Discussion, Supplementary Table S25 |
| `13_shrinkage_estimators.R` | apeglm (both optimizers) and ashr fold changes compared with the normal prior | console | Methods 2.3, Table 3 |
| `14_full_cohort_46_donors.R` | All 46 donors; 40 adults with sex, age and trauma-related death as covariates | `~/Desktop/Sensitivity_analyses/` | Methods 2.4, Section 3.3, Table 3 |
| `15_blood_score_correlations.R` | Blood score by group and by cause of death | console | Methods 2.4 |
| `16_smoking_model.R` | Smoking-adjusted model scored with the prespecified criteria | `~/Desktop/Sensitivity_analyses/` | Methods 2.4, Table 3 |
| `17_enrichment_background_sizes.R` | Numbers of tested genes with Entrez, GO and KEGG annotation | console | Methods 2.5 |
| `18_patch_transcripts.R` | The 12,136 patch and haplotype transcripts: mapping, reassignment to primary genes, rerun of the primary analysis, *APBA1* patch-copy share | `~/Desktop/Sensitivity_analyses/` | Methods 2.2, Section 3.3, Table 3 |
| `19_pubmed_search_terms.R` | PubMed search terms for each gene: symbol, unambiguous aliases, official name, UniProt names | console | Methods 2.3, Supplementary Table S2 |
| `20_brainspan_levels_and_gene_types.R` | BrainSpan expression levels, GENCODE gene types, *FOXH1*/*KIFC2* correlation | console | Methods 2.7, Section 3.6 |
| `21_count_distribution_checks.R` | Count-distribution checks for the five low-detection increased genes | console | Methods 2.4, Supplementary Table S3 |
| `22_inhibitory_cluster_markers.R` | Interneuron marker expression in the inhibitory clusters of Tran et al. (2021) | `~/Desktop/Sensitivity_analyses/SingleNucleus/` | Methods 2.6, Supplementary Table S4 |
| `23_transcript_assignment_FOXH1_CD160.R` | Share of reads per transcript for *FOXH1* and *CD160* | console | Section 3.5, Supplementary Table S3 |
| `24_brainspan_developmental_statistics.R` | Region-stratified regressions on donor-level values and pooled mixed model with a donor random intercept | `~/Desktop/Sensitivity_analyses/BrainSpan/` | Methods 2.7, Section 3.6, Supplementary Tables S21–S23 |
| `25_single_nucleus_celltype_tables.R` | Mean expression of the 20 genes per cell type and donor; peak cell type per gene | `~/Desktop/Sensitivity_analyses/SingleNucleus/` | Methods 2.6, Sections 3.4–3.5, Supplementary Tables S18–S20 |
| `26_cohort_balance_and_Chang_overlap.R` | Group comparison of age, pH, PMI, drug-related death, substance use and smoking; overlap with the 761 genes of Chang et al. (2017) | `~/Desktop/Sensitivity_analyses/` | Methods 2.1, Sections 3.1–3.2, Supplementary Table S7 |
| `27_Zhang_2026_independent_cohort.R` | Prespecified comparison with Zhang et al. (2026), chance expectation and direction agreement | `~/Desktop/Sensitivity_analyses/` | Methods 2.4, Discussion, Supplementary Table S24 |
| `28_Carlyle_proteome_age_trends.R` | Detection floor and Spearman age correlations of amygdala protein abundance in Carlyle et al. (2017) | `~/Desktop/Sensitivity_analyses/` | Methods 2.7, Section 3.6 |

### `figures/`

| Script | Output folder | Output |
|---|---|---|
| `Figure1.R` | `~/Desktop/Figure1/` | Figure 1 (volcano plot, heatmap, GO dot plot, neuronal pathways) |
| `Figures2_to_10.R` | `~/Desktop/Figures_2_to_10/` | Figures 2–10 (donor values, single-nucleus expression, BrainSpan trajectories) |
| `Supplementary_Figures_S1_S3.R` | `~/Desktop/Supplementary_Figures/` | Supplementary Figures S1–S3 |
| `png_to_tiff.R` | same folders | LZW-compressed 300-dpi TIFF of every figure PNG (run after the three figure scripts) |

Figures are saved as 300-dpi PNG files; `png_to_tiff.R` converts them to the TIFF files submitted with the manuscript.

## Notes

- Paths are set at the top of each script. All scripts use the same Salmon folder and `tx2gene.csv`.
- Supplementary Table S2 (PubMed records) was compiled by hand from searches run with the terms printed by script 19.
- Causes of death in Table 1 are condensed by hand from the clinical records in Chang et al. (2017), Supplementary Table S1.
