# annotation-benchmark

The cell-type annotation benchmark, split in two linked Nextflow pipelines. It continues the `unlabeled-cells-cutoff` branch of `nextflow_eval_pipeline`.

| Stage | Pipeline | Does | Changes |
|---|---|---|---|
| 1 | `predict/` | Maps queries and predicts per-cell label probabilities (SCVI RF, SCVI kNN, Seurat) | Rarely, and every rerun is slow |
| 2 | `score/` | For every cutoff: calls cells unknown below the cutoff, scores them, plots confusion matrices, writes the author-unlabeled unknown rates (QC plots and the MultiQC report are switched off for now) | Often (for example adding unknown as a class), and a rerun is cheap |

Stage 2 reads only what stage 1 publishes, so scoring logic can change without repeating a prediction.

## Layout

| Path | Contents |
|---|---|
| `predict/` | Stage 1 pipeline (`main.nf`, `modules/`, `subworkflows/`, `bin/`, `params.mm.json`, `params.hs.json`) |
| `score/` | Stage 2 pipeline (same structure; `bin/classify_all.py` scores every cutoff in one task) |
| `lib/utils.py` | Shared helpers, symlinked into both `bin/` dirs |
| `meta/`, `assets/` | Relabel tables (`meta/relabel_<organism>/`, 17 human studies), census maps, marker genes, gene mapping, MultiQC config |
| `data/` | Symlinks to results on cosmos: `human` (stage 1 human run), `refs_scvi/` and `refs_seurat/` (reference storeDir caches, one `<organism>` link each: human from `knn-and-ma-et-al`, mouse from `census-map-fixes`). No `mouse` link until a mouse run of this pipeline exists. The data itself lives on cosmos |
| `scripts/` | `build_unlabeled_queries.py`, tests and one-off helpers |
| `docs/` | Notes carried over from the branch |

## Stage 1 output

`<predict outdir>` = `/cosmos/data/nextflow-eval-pipeline/predictions/<branch>/<census>/<organism>/<subsample_query>/<ref_split>/<normalization>/ref_<N>`

```
<predict outdir>/
  predictions/<method>/<study>/<ref>/<query>/
      <query>.obs.relabel.tsv   query cells with ground truth and QC columns
      probs.tsv.gz              per-cell probability of every reference label
      ref_counts.tsv            reference cells per label (ref_support)
      ref_region.yaml           reference region mapping
  queries/<query>_raw.h5ad      symlink into work/ for inspection only (stage 2 does not read it; the QC columns are in the obs.relabel.tsv)
  params.yaml                   parameters, git commit
```

Stage 1 has no cutoff and no `use_gap`.

## Stage 2 output

`nextflow run score/main.nf --predict_dir <predict outdir>` writes to the same place as the old single pipeline, with `gap_<use_gap>` above `ref_<N>`:

```
.../results/<prefix>/gap_<use_gap>/ref_<N>/cutoff_<c>/<method>/<study>/<ref>/<query>/
    label_transfer_metrics/  predicted_meta/  unlabeled_qc/  confusion/  [qc_plots/ and multiqc_report.html only when QC_REPORTING is enabled in score/main.nf]
.../score_params.yaml        parameters, git commit, sha256 of the stage 1 params and the mapping file
```

`--cutoffs` takes a list (default 0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.5, 0.75). `--qc_cutoffs` limits the QC plots to some of them (only used when QC_REPORTING is enabled). The probabilities are loaded once per method, reference and query, so adding a cutoff costs only the scoring.

## Checks

`scripts/test_score_legacy.sh` rebuilds a stage 1 dir from the finished mouse run of the old pipeline (`scripts/legacy_predict_dir.py`), scores it at cutoffs 0 and 0.25, and compares every table with the old output (`scripts/compare_score_runs.py`).
