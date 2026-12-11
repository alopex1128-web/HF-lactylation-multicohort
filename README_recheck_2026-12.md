# Re-check analyses (December 2026)

This folder contains the scripts, inputs, outputs and run logs of the re-check analyses reported in the manuscript
*Lactylation-related gene expression in heart failure: ten genes replicate across cohorts, but high discrimination does not show specificity* (Additional file 2 of the article). The main analysis pipeline (preprocessing,
LASSO model, WGCNA, enrichment, immune deconvolution, Mendelian randomization) is not part of this archive; it is
published at https://github.com/alopex1128-web/HF-lactylation-multicohort (folder R_scripts). Each script here either revises one script of the main pipeline or was added for a specific re-check.
The header of every script states which of the two applies.

## Requirements

R 4.6.1 was used for the main pipeline runs (scripts 01 to 11) and for the fully nested cross-validation (script 12); the analyses added during revision (scripts 14, 16, 16b, 17b, 17d, 18 and 23) were run in R 4.5.3 on Linux (limma 3.68.5, glmnet 5.0, pROC 1.19.1, edgeR 4.10.7), scripts 13, 17a, 17c, 19, 20, 22 and 24 in Python 3 (scripts 17a and 17c with h5py 3.15.1 and pandas 2.2.3). Session information of the revision runs is stored with their outputs. Scripts were written for Windows and also run on Linux.

| Script | Packages |
|---|---|
| 01 | limma, sva, data.table, pheatmap, VennDiagram, ggplot2, ggrepel, the platform annotation packages (hugene11sttranscriptcluster.db, hgu133a.db) |
| 02 | glmnet, pROC |
| 03 | WGCNA |
| 04 | data.table, ggplot2 |
| 05 | hdf5r, Matrix, data.table, ggplot2 |
| 06 | ieugwasr, TwoSampleMR, data.table |
| 07, 07b | clusterProfiler, org.Hs.eg.db |
| 08 | data.table, org.Hs.eg.db |
| 09 | recount3, SummarizedExperiment, edgeR, limma, org.Hs.eg.db, pROC |
| 14, 16 | limma, glmnet (5.0), pROC |
| 23 | limma, sva, glmnet (5.0), pROC |
| 10, 11, 12 | data.table; 12 also limma, glmnet, pROC |
| 13 | Python 3 with scipy (pairwise r2 from the Ensembl REST API) |
| 19 to 22 | Python 3 with numpy, pandas, scipy (19, 22) and matplotlib (20 to 22) |

## Layout

```
scripts/     numbered R scripts (see table below)
inputs/      small input files: the 332-gene list, sample labels and order of the discovery cohort,
             the per-variant MR instrument table (S10_MR_instruments.csv), and the GTEx v8 left-ventricle
             eQTL export (hits_heart_lv.tsv.gz, 36 MB uncompressed, downloaded from the GTEx Portal)
outputs/     result tables and figures of each re-check, by topic
run_logs/    console output of the runs that produced the outputs
data/        archived list files used by scripts 12 to 13 (the archived discovery matrix is not
             included, see below)
figures/     figure files written by scripts 21, 22, 24 and 25
reference/   S1b_DLRGs_main_as_submitted.csv, the DLRG table of the originally submitted version, read by script 11
```

Large public data sets are not included: the GEO series matrices (GSE57338, GSE5406, GSE116250), the eight
single-nucleus h5ad files of the Reichart et al. atlas (CELLxGENE Discover; script 05 uses seven of them, script 17a all eight), and the OpenGWAS and recount3
resources, which the scripts query directly.

Four derived data files are also not included, because of the file-size limit of the journal: the archived
discovery expression matrix (`data/gse57338_expr_sym.csv.gz`, 17 MB) and the per-donor pseudobulk counts of
all genes for cardiomyocytes, fibroblasts and endothelial cells
(`outputs/single_nucleus/pseudobulk_all_genes/`, 8 MB together). All four are in the repository named above
at the same paths. The count files are written by script 17c; the matrix used by script 23 is the archived
one or, when present in `data/`, the one written by script 11.

## Order of execution

Put the GEO series matrices in a folder `GEO_data/` next to `scripts/` (the folder and file names expected by
script 01 are listed at its top) and set the working directory to that level. Run each file with `Source`.

| Order | Script | Purpose | Output in the manuscript | Internet |
|---|---|---|---|---|
| 1 | `01_M1_preprocessing_limma_v2_1.R` | Preprocessing, differential expression, DLRGs, cross-cohort replication | Tables S1, S1b, S15; Figure 2 | no |
| 2 | `02_M2_lasso_model_v9_1.R` | 13-gene LASSO model, validation, cutoff transport | Tables 2, S17; Figure 3 | no |
| 3 | `03_M3b_wgcna_null_v2.R` | Module enrichment of DLRGs against two nulls | Table S14; Figure 4C | no |
| 4 | `04_M12_donor_inflammation_v2.R` | Donor inflammatory score | Table S9; Figure S1 | no |
| 5 | `05_P4_singlecell_v2.R` | Single-nucleus mapping of the panel | Tables S21a-e; Figure 8 | no |
| 6 | `06_P5_pqtl_v2.R` | Plasma pQTL instrument screen | Tables S20, S20b | yes |
| 7 | `07_M4b_enrichment_LRGbackground.R` | GO and KEGG against two backgrounds | Tables S4b, S18, S18b | yes |
| 8 | `07b_M4b_KEGG_only.R` | KEGG against two backgrounds (second run) | Table S4b | yes |
| 9 | `08_M7b_GTEx_LV_availability_screen.R` | Left-ventricle eQTL availability | Table S22 | no |
| 10 | `09_M13_GSE116250_count_sensitivity.R` | GSE116250 from gene counts | Tables S23a-c | yes |
| 11 | `10_P1_unify_lrg_list.R` | Gene-symbol reconciliation of the 332-gene list | (input for script 12) | yes |
| 12 | `11_P2b_export_discovery_matrix.R` | Export of the discovery matrix of script 01; DLRG count check | (input for script 13) | no |
| 13 | `12_P3_nested_cv_unified.R` | Fully nested cross-validation (primary run) | Tables S19a, S19b | no |
| 14 | `13_strict_ld_clumping.py` | Strict-LD clumping of the instruments of five genes (Python) | Table S16 | yes |
| 15 | `14_repeated_nested_cv.R` | Nested cross-validation repeated with ten fold partitions | Tables S19c to S19f | no |
| 16 | `16_random_list_control.R` | Nested cross-validation applied to 40 random gene lists that exclude the curated genes (control), plus a stratified-fold run | Tables S24, S24b | no |
| 17 | `16b_random_list_control_matched.R` | Nested cross-validation applied to 200 random gene lists drawn from the mean-expression and variance strata of the curated genes, each also scored in GSE5406 and GSE116250 | Tables S24c, S24d | no |
| 18 | `17a_sn_pseudobulk_counts.py` | Per-donor pseudobulk counts of the 56 DLRGs in the eight cell-type files, including mural cells (Python, h5py). Version 2 of 11 December 2026 excludes nuclei labelled "unknown" (cell type or donor), as script 05 does; the earlier version did not, which changed the counts of the macrophage, lymphocyte and mural files and therefore Table S21g | input for script 17b | no |
| 19 | `17b_sn_voom_share.R` | Pooled-count shares without and with the mural-cell file. Its second part (limma-voom on the 56 DLRGs only) is superseded by scripts 17c and 17d and is not used in the article | Table S21g | no |
| 19a | `17c_sn_pseudobulk_all_genes.py` | Per-donor pseudobulk counts of all genes in the cardiomyocyte, fibroblast and endothelial files (Python, h5py) | input for script 17d | yes |
| 19b | `17d_sn_voom_full_gene_set.R` | Count-based re-analysis of the DCM versus non-failing comparison with limma-voom, the mean-variance trend estimated from all expressed genes; the 56 DLRGs are extracted from the result | Table S21f | no |
| 20 | `18_bulk_adjusted_sensitivity.R` | Etiology-specific nested cross-validation; donor-inflammation and immune-composition sensitivity of the 56 DLRGs | Tables S26a, S26b | no |
| 21 | `19_mr_error_models.py` | Mendelian randomization of the 26 testable genes under three error models, computed from the per-variant data of Table S10 | Table S12b | no |
| 22 | `20_figure7_redraw.py` | Figure 7 drawn from Table S12b | Figure 7 | no |
| 23 | `21_core_gene_effects.py` | Effect sizes and 95% confidence intervals of the ten core replicated genes in the four contrasts | Table S15b, Figure 2C | no |
| 24 | `22_immune_lineage_figure.py` | Figure 6: MCP-counter and EPIC populations of the discovery cohort and direction table | Figure 6 (recomputes Table S6b) | no |
| 25 | `23_sva_sensitivity.R` | Sensitivity of the discovery-cohort results to 15 surrogate variables in the model and in the screening step of the nested cross-validation | Tables S27a to S27d | no |
| 26 | `24_calibration_figure.py` | Calibration of the model score in the three cohorts (Table S17e; Figure 3C and 3D) | Table S17e | no |
| 27 | `25_figure_panels.R` | Base-graphics version of the six panels 2C, 3C, 3D, 6A, 6B and 6C from the same input tables; the article uses these versions of the six panels (Table S6b is recomputed; the calibration figures of Table S17e are rewritten) | Figure 2C, 3C, 3D, 6A, 6B, 6C | no |

Runtime is roughly 35 minutes for scripts 1, 2 and 4 to 10 together, 1 to 3 hours for script 3 and 20 to 40 minutes
for script 5, on a desktop computer.

## Notes

* Scripts marked as revised versions of the main pipeline keep the logic of the original scripts; the changes are
  listed in the script header and marked `[v2]` or `[v9]` in the code.
* Scripts 10 to 13 read files from `data/` and `output/` next to the working directory; copy the files of
  `inputs/` into `data/` or set the paths at the top of the script. The discovery expression matrix for script 13
  (`gse57338_expr_sym_M1.csv.gz`) is written by script 11 and is not included.
* The file `inputs/hits_heart_lv.tsv.gz` must be decompressed to `hits_heart_lv.tsv` before script 08 is
  run (for example with `gzip -d inputs/hits_heart_lv.tsv.gz`); script 08 reads the uncompressed file.
* Script 05 needs the file `GEO_data/output/GSE57338_processed.rds`, which script 01 writes when the GEO series matrix
  of GSE57338 is in `GEO_data/`; the file is not included because of its size (46 MB).
* Working directory: the folder that contains `scripts/`, `inputs/`, `outputs/` and `run_logs/` (for example
  `Rscript scripts/16_random_list_control.R`). Scripts 14 and 16 write to `output/` next to the working directory and create it if
  it is absent; in this archive their results are stored under `outputs/nested_cross_validation/` (script 14, Tables S19c to S19f), `outputs/random_list_control/` (scripts 16 and 16b, Tables S24 to S24d), `outputs/single_nucleus/` (scripts 17a to 17d, Tables S21f and S21g), `outputs/mr_error_models/` (script 19, Table S12b), `outputs/core_gene_effects/` (script 21, Table S15b), `outputs/immune_lineage/` (script 22) and `outputs/sva_sensitivity/` (script 23, Tables S27a to S27d) and `outputs/calibration/` (script 24, Table S17e)
  and `outputs/nested_cross_validation/` (script 18, Tables S26a and S26b), with the console logs in `run_logs/`.
* Commands, run from the working directory (R 4.6.1 for scripts 01 to 12; R 4.5.3 for scripts 14, 16, 16b, 17b, 17d, 18 and 23; Python 3 for scripts 13, 17a, 17c, 19, 20, 22 and 24):
  `Rscript scripts/01_M1_preprocessing_limma_v2_1.R` (writes `GEO_data/output/GSE57338_processed.rds` from the GSE57338 series matrix);
  `Rscript scripts/12_P3_nested_cv_unified.R` with `LIST_MODE <- "exact"` and `MATRIX_FILE <- "data/gse57338_expr_sym_M1.csv.gz"` (primary nested cross-validation,
  Tables S19a and S19b and the conditional bootstrap); `Rscript scripts/14_repeated_nested_cv.R` (Tables S19c to S19f);
  `Rscript scripts/16_random_list_control.R` (Tables S24 and S24b), `Rscript scripts/16b_random_list_control_matched.R` (Tables S24c and S24d; results are written after every single list),
  `python scripts/17a_sn_pseudobulk_counts.py inputs/dlrg56_symbols.txt data/singlecell outputs/single_nucleus/pseudobulk cardiomyocytes,fibroblasts,endothelial,macrophages,lymphocytes,neuronal,adipocytes,mural` (the 56 DLRGs; every output file carries the same 56 gene columns, with zero counts for genes missing from a file)
  followed by `Rscript scripts/17b_sn_voom_share.R` (Table S21g), `python scripts/17c_sn_pseudobulk_all_genes.py data/singlecell/cardiomyocytes.h5ad outputs/single_nucleus/pseudobulk_all_genes/cardiomyocytes_pseudobulk_all_genes.csv.gz` (likewise for fibroblasts.h5ad and endothelial.h5ad; counts of all genes), `Rscript scripts/17d_sn_voom_full_gene_set.R` (Table S21f) and `Rscript scripts/18_bulk_adjusted_sensitivity.R` (Tables S26a and S26b);
  `python scripts/19_mr_error_models.py` (Table S12b) followed by `python scripts/20_figure7_redraw.py` (Figure 7); `python scripts/21_core_gene_effects.py` (Table S15b and Figure 2C) `python scripts/22_immune_lineage_figure.py` (Figure 6) `Rscript scripts/23_sva_sensitivity.R` (Tables S27a to S27d; reads the discovery matrix of `data/`) and `python scripts/24_calibration_figure.py` (Table S17e; Figure 3C and 3D).
  `Rscript scripts/25_figure_panels.R` (base R, no package; reads `inputs/panel_redraw/` and writes the six panels of the article to `figures/`).
  Scripts 12, 14 and 16 print the session information
  (`sessionInfo()`) at the end of the run; script 16 also writes it to `output/random_list_control_sessionInfo.txt`.
* Paths inside the scripts are relative, except for three placeholders of the form `<project folder>` in scripts 05
  and 08, which must be set to the local location of the single-nucleus files and of the GTEx export.
* One line was removed from the log of script 06: its final message (`No gene has a cis instrument; MR was not run.`), which the version run on 8 December 2026 issued with `stop()` after the status table had been written. Nothing else was changed in the log. The current version of the script ends with a message instead of `stop()`; the analysis code is unchanged.
* Comments and console messages of all scripts are in English. For the scripts derived from the original pipeline, only comments and message texts were translated; the analysis code is the version that produced the outputs.
* Software and resources: R 4.5.3 with limma 3.68.5, glmnet 5.0, pROC 1.19.1 and sva (scripts 14, 16, 16b, 17b, 17d, 18 and 23, including the repeated nested cross-validation and the random-list control); WGCNA (script 03); TwoSampleMR (Mendelian randomization of the original pipeline); glmnet 5.0; GTEx v8; eQTLGen (2018 release); HERMES (GWAS Catalog GCST009541); the
  plasma proteome pQTL dataset of Sun et al. 2018 (OpenGWAS, queried on 8 December 2026); CELLxGENE Discover, Reichart et al.
  DCM/ACM heart cell atlas; recount3 (project SRP151309, GENCODE v26); KEGG hsa annotation retrieved on 7 and 8 December 2026.
  GEO series matrices were downloaded in August 2026.
* Two logs carry a dated note in their first lines: `sn_voom_share_run_log.txt` (its voom part is superseded by `sn_voom_full_gene_set_run_log.txt`, Table S21f) and `enrichment_M4b_GO_run_log.txt` (the KEGG comparison stopped with a download error and was repeated as script 07b; see the note).
* The console logs in `run_logs/` are unedited except that local paths outside the project were replaced by `<project folder>` or `<R library>`, that messages written in another language were translated, and that one line was removed from the log of script 06 (see below). The log of script 07 (`enrichment_M4b_GO_run_log.txt`) contains an R error raised while clusterProfiler tried to update its cache during the online KEGG annotation (SSL connection error on 8 December 2026); the annotation was read from the KEGG REST service in the same session and all result files were written afterwards.

## Run status

| Group | Status |
|---|---|
| Scripts 01 to 12, 14 to 19 (R), 13, 17a, 17c, 19, 20, 22 and 24 (Python) | Completed; final outputs and logs included |
| Script 07 (GO enrichment with the LRG list as background) | Network errors of the KEGG online annotation during the run; the results were written in the same session through the KEGG REST interface (see the log) |
| Script 06 (plasma pQTL) | Completed without a cis instrument; the status table was written. Three queries returned an empty list, which was confirmed by a direct request (HTTP 200, no variants) |
| Script 17a (version 2, 11 December 2026) | Completed for the eight cell-type files after nuclei labelled "unknown" were excluded; the resulting count files are in `outputs/single_nucleus/pseudobulk/`. A console log of this rerun was not kept |
| Scripts 05 and 08 | Require local paths to be set (`<project folder>`) and the single-nucleus or GTEx files to be present |
| Script 16b | Console log split into two segments; the final summary is in `outputs/random_list_control/random_list_control_matched_summary.txt` |
| Scripts 16 and 16b | Segment summaries in the logs end with a literal `/N` in place of the number of lists; the CSV files are the final result |
* Scripts 21 and 22 read small tables extracted from the outputs of the main pipeline (`inputs/core_gene_limma_rows.csv`, the limma rows of the ten core genes; `inputs/MCPcounter_scores.csv`; `inputs/Table_S6c_EPIC_summary.csv`); the full limma tables are in the main repository. Scripts 21, 22 and 24 write earlier versions of these panels to `figures/`; the panels used in the article are the base-graphics versions of script 25 (`inputs/panel_redraw/` holds the same tables), in which panel C of Figure 2 is placed below the original panels A and B.
* Script 23 uses the archived discovery matrix (`data/gse57338_expr_sym.csv.gz`) with the harmonized list; on this matrix the full-cohort screening gives the same 56 DLRGs as the primary matrix. The matrix written by script 11 is used instead when it is present in `data/`. The run log of script 23 is `outputs/sva_sensitivity/sva_sensitivity_runlog.txt`.