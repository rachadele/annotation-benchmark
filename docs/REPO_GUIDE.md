# Guide to Rachel's repos

Written 2026-10-02. All repos are under `github.com/rachadele`. Each has one `main` branch unless noted. The benchmark compares cell type annotation methods on single-cell studies from Gemma, for human and mouse brain.

Start with `annotation-benchmark`, then `cell_annotation_summary.nf`, then pick an analysis from sections 3 to 5.

## 1. The benchmark pipeline

| Repo | Purpose |
|---|---|
| `annotation-benchmark` | Predicts a cell type for every query cell with three methods (scVI random forest, scVI kNN, Seurat) in `predict/`, then scores them at every probability cutoff in `score/`. It replaces the retired `nextflow_eval_pipeline`. |
| `get_gemma_data.nf` (public) | Downloads single-cell studies from Gemma and writes the per-sample h5ad files every other repo reads. |

## 2. Summaries and dashboards

| Repo | Purpose |
|---|---|
| `cell_annotation_summary.nf` | Aggregates the benchmark output into F1 tables and figures. Its `label_results.tsv.gz` and `sample_results.tsv.gz` files are the main inputs for the analyses below. |
| `cell-assignment-metrics` | Scores individual predictions of each benchmark run, as opposed to the aggregate F1 scores. |
| `evaluation-dashboard` | Browser dashboard over pre-aggregated tables of the benchmark summaries. |

## 3. Analyses of benchmark results

| Repo | Purpose |
|---|---|
| `glmm-precision-recall` | Tests whether the choice of classifier changes per-cell-type precision and recall, using a binomial mixed model. |
| `paired-f1-wilcoxon` | A rougher check of the same question, with paired Wilcoxon tests on per-cell-type F1. |
| `unlabeled-cutoff-eval` | Tests whether the probability cutoff marks cells the study authors left unlabeled as unknown, without losing labeled cells. |
| `mask-annotation-overlap` | Looks at the mouse cells the authors left unannotated: their quality, and how they overlap with the pipeline's QC filter. |

## 4. Cell type heterogeneity (these do not read benchmark results)

They read h5ad files and the census maps in `annotation-benchmark/meta/`.

| Repo | Purpose |
|---|---|
| `clustering-analysis` | Clusters several datasets together to find cell type labels that are inconsistent across studies. |
| `metaneighbor-analysis` | Tests whether each cell type replicates across studies with MetaNeighbor, in mouse and human. |
| `microglia-opc-classifier` | Investigates why microglia are labeled Macrophage and OPC subtypes are confused. |
| `visualize-celltype-markers` | Checks whether each study's own labels express the expected marker genes, independent of any classifier. |

## 5. Re-annotation of schizophrenia cohorts (Aim 2)

| Repo | Purpose |
|---|---|
| `nf-annotation-grid` | Re-annotates the schizophrenia cohorts across the benchmarked method grid. It has not been run yet. |
| `psychENCODE-reanalysis` (public) | Reanalyzes PsychENCODE data, including differential expression and F1 annotations. |

## 6. Manuscript

| Repo | Purpose |
|---|---|
| `sc-manuscript` | Text, figures and notes for the single-cell manuscript. Work is on the branch `three-classifier-rewrite`, merged into `main`. |
| `comp_exam` | Drafts, figures and notes for the comprehensive exam. |

## Where the results are

Each kept result is a pair of tables under `aggregated_results/files/` in `cell_annotation_summary.nf/2024-07-01/`:

| Organism | Folder | Source run |
|---|---|---|
| Human | `homo_sapiens_three_classifier` | `knn-and-ma-et-al`, three methods |
| Mouse | `mus_musculus_census_map_fixes` | `census-map-fixes`, three methods |

The tables are gitignored, so they are not on GitHub. Copies with sha256 sums are in `/space/grp/rschwartz/rschwartz/evaluation_summary_results_keep/`.

## Things that can confuse

- The old pipeline `nextflow_eval_pipeline` is public but retired. Its branches were merged into one and the code lives on in `annotation-benchmark`.
- Figures named `*_main_branch` come from deleted runs. They are kept as frozen baselines and cannot be regenerated.
- `sc-annotation-pipeline-rachel-dev` is the lab's `PavlidisLab/sc-annotation-pipeline`, on the branch `mouse-fixes`. It is not part of this share.
