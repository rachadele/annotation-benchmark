# Guide to Rachel's repos

All repos are under `github.com/rachadele`, each on `main` unless noted. The benchmark compares cell type annotation methods on Gemma single-cell studies, human and mouse brain. Start with `annotation-benchmark`, then `cell_annotation_summary.nf`.

## Pipeline and summaries

| Repo | Purpose |
|---|---|
| `annotation-benchmark` | Predicts cell types with scVI RF, scVI kNN and Seurat (`predict/`), then scores every probability cutoff (`score/`). Replaces the retired `nextflow_eval_pipeline`. |
| `get_gemma_data.nf` (public) | Downloads Gemma studies as the per-sample h5ad files the other repos read. |
| `cell_annotation_summary.nf` | Aggregates benchmark output into F1 tables and figures, the main input for the analyses below. |
| `cell-assignment-metrics` | Scores individual predictions of each run, not aggregate F1. |
| `evaluation-dashboard` | Browser dashboard over the benchmark summaries. |

## Analyses of benchmark results

| Repo | Purpose |
|---|---|
| `glmm-precision-recall` | Tests whether classifier choice changes per-cell-type precision and recall (binomial mixed model). |
| `paired-f1-wilcoxon` | Rougher check of the same question with paired Wilcoxon tests on F1. |
| `unlabeled-cutoff-eval` | Tests whether the probability cutoff flags author-unlabeled cells as unknown without losing labeled ones. |
| `mask-annotation-overlap` | Examines the mouse cells authors left unannotated and how they overlap with the QC filter. |

## Cell type heterogeneity (no benchmark results, only h5ad files and census maps)

| Repo | Purpose |
|---|---|
| `clustering-analysis` | Clusters datasets together to find labels that are inconsistent across studies. |
| `metaneighbor-analysis` | Tests whether each cell type replicates across studies (MetaNeighbor). |
| `microglia-opc-classifier` | Investigates why microglia are called Macrophage and OPC subtypes are confused. |
| `visualize-celltype-markers` | Checks whether each study's labels express the expected marker genes. |

## Schizophrenia re-annotation and manuscripts

| Repo | Purpose |
|---|---|
| `nf-annotation-grid` | Re-annotates the schizophrenia cohorts across the benchmarked methods (not yet run). |
| `psychENCODE-reanalysis` (public) | Reanalyzes PsychENCODE data, including differential expression. |
| `sc-manuscript` | Single-cell manuscript; work was on `three-classifier-rewrite`, now merged into `main`. |
| `comp_exam` | Comprehensive exam drafts and figures. |

## Where the results are

The kept results are `label_results.tsv.gz` and `sample_results.tsv.gz` in `cell_annotation_summary.nf/2024-07-01/homo_sapiens_three_classifier` (human) and `mus_musculus_census_map_fixes` (mouse), under `.../aggregated_results/files/`. They are gitignored, so they are not on GitHub. Copies with sha256 sums are in `/space/grp/rschwartz/rschwartz/evaluation_summary_results_keep/`.

## Things that can confuse

- `nextflow_eval_pipeline` is public but retired; its code lives on in `annotation-benchmark`.
- Figures named `*_main_branch` come from deleted runs and are frozen baselines.
- `sc-annotation-pipeline-rachel-dev` is the lab's `PavlidisLab/sc-annotation-pipeline` (branch `mouse-fixes`) and is not part of this share.
