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
  queries/<query>_raw.h5ad      symlink into work/ for inspection only (stage 2 does not read it; the QC columns are in the obs.relabel.tsv)
  params.yaml                   parameters, git commit
```

Stage 1 has no cutoff and no `use_gap`.

## Stage 2 output

`nextflow run score/main.nf --predict_dir <predict outdir> --ref_dir <reference storeDir>/refs` (the storeDir has one folder per ref subsample, so use the `sub_<N>` that matches `ref_<N>`) writes to the same place as the old single pipeline, with `gap_<use_gap>` above `ref_<N>`:

```
.../results/<prefix>/gap_<use_gap>/ref_<N>/cutoff_<c>/<method>/<study>/<ref>/<query>/
    label_transfer_metrics/  predicted_meta/  unlabeled_qc/  confusion/  [qc_plots/ and multiqc_report.html only when QC_REPORTING is enabled in score/main.nf]
.../score_params.yaml        parameters, git commit, sha256 of the stage 1 params and the mapping file
```

`--cutoffs` takes a list (default 0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.5, 0.75). `--qc_cutoffs` limits the QC plots to some of them (only used when QC_REPORTING is enabled). The probabilities are loaded once per method, reference and query, so adding a cutoff costs only the scoring.

## Checks

`scripts/test_score_legacy.sh` rebuilds a stage 1 dir from the finished mouse run of the old pipeline (`scripts/legacy_predict_dir.py`), scores it at cutoffs 0 and 0.25, and compares every table with the old output (`scripts/compare_score_runs.py`).

`scripts/compare_predict_runs.py` checks stage 1 against the old pipeline on the queries that were re-run. For the human unlabeled run (276 queries, 9,108 sets, `validation/predict_vs_old_human/`), the top probability per cell matched the old `knn-and-ma-et-al` output for all 303,600 compared cells of scVI RF and scVI kNN. Seurat matched in every set without extra cells (all of Ling-2024) and differed in 916 of the 924 sets where the new query includes author-unlabeled cells, which is expected because Seurat's normalization and anchoring use the whole query.

`scripts/compare_f1_old_new.py` compares query-level F1 and accuracy of a `score/` run with the old pipeline. On the human subset `GSE180670` and `GSE211870` (88 sets per method, cutoffs 0 and 0.25, `validation/f1_old_vs_new_human/`), scVI RF and kNN scores were identical in every set. Seurat's mean macro F1 went from 0.634 to 0.651 and accuracy from 0.692 to 0.736 (31 sets higher, 15 lower, 42 identical), so extra unlabeled cells in the query did not lower Seurat's scores on average.


## Branch split-glutamatergic-family

This branch splits the mouse Glutamatergic family into cortical and hippocampal families. See `docs/glutamatergic-family-split.md` for the design and `scripts/make_split_predict_dir.py` for scoring an unsplit stage 1 run under the split.

## Software environment

Create the R env with `CONDA_CHANNEL_PRIORITY=strict conda env create -f envs/r-manuscript.yml` (conda-forge and bioconda only, R 4.3.3) or rebuild it exactly with `conda create -n r-manuscript --file envs/r-manuscript.lock.txt`; create the Python env with `conda env create -f envs/scanpyenv.yml`.

## Paths

We moved site-specific paths into one file, `config/paths.env` (workspace, Nextflow results and work roots, conda env directory, sc-annotation-pipeline checkout). An environment variable with the same name overrides each value. Python reads them through `lib/repo_paths.py`, R through `lib/repo_paths.R` and shell scripts through `config/load_paths.sh`. Paths inside this repo resolve from the repo root. The Nextflow pipelines took the same values as params with defaults (`conda_envs`, `nf_root`, `nf_work`). The defaults point to the locations used so far, so runs behaved as before.

## Manuscript outputs, license and citation

This repository drew no manuscript figure itself. Its predictions and scores fed evaluation_summary.nf (Figure 2, Tables S1 to S4) and benchmark-post-hoc (Figures 3, S3 and S5 to S9). The configs call the R env `r4.3`; build it from `envs/r-manuscript.yml` with `conda env create -p $CONDA_ENVS/r4.3 -f envs/r-manuscript.yml`. Nextflow reads conda environments from `CONDA_ENVS` (default `$HOME/anaconda3/envs`), so create each env from `envs/` under that directory with the name the configs use. The code is released under the Apache License 2.0 (`LICENSE`); cite it with `CITATION.cff`.
