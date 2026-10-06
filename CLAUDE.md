# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

Cell-type annotation benchmark, split into two linked Nextflow (DSL2) pipelines. It continues the `unlabeled-cells-cutoff` branch of `nextflow_eval_pipeline` (a sibling directory). See `README.md` for output layouts and `docs/handoff-unlabeled-cells-cutoff.md` for the author-unlabeled-cells design and the code paths it touches.

## Architecture

- `predict/` (stage 1) maps queries to the scVI model and writes per-cell label probabilities for SCVI RF, SCVI kNN and Seurat. It has no cutoff and no `use_gap`. Reruns are slow, so change it rarely.
- `score/` (stage 2) reads only what stage 1 published (`--predict_dir`) and, for every cutoff, calls cells "unknown" below the cutoff, scores them, and plots confusion matrices. The QC plots and MultiQC report (`QC_REPORTING`) are commented out in `score/main.nf` for now. `bin/classify_all.py` scores all cutoffs in one task, so adding a cutoff costs only scoring. Reruns are cheap.
- `lib/utils.py` is the single shared helper module. `predict/bin/utils.py` and `score/bin/utils.py` are symlinks to it, so edit `lib/utils.py` only.
- `data/` holds symlinks to results on cosmos (`human`, `refs_scvi/<organism>`, `refs_seurat/<organism>`).
- `meta/` holds relabel tables (`relabel_<organism>/<study>_relabel.tsv`) and census maps. `assets/` holds marker genes, gene mapping and the MultiQC config. Pipeline params files point into these.
- Output paths encode the run: `predict` writes under `/cosmos/data/nextflow-eval-pipeline/predictions/<branch>/<census>/<organism>/<subsample_query>/<ref_split>/<normalization>/ref_<N>`. `score` derives its `outdir` from `--predict_dir` by swapping `/predictions/` for `/results/` and inserting `gap_<use_gap>` above `ref_<N>` (`score/conf/params.config`). Keep that path shape, since `evaluation_summary.nf` and other consumers read it.
- Author-unlabeled cells carry the ground truth `author_unlabeled`. They are kept out of precision/recall/F1 and the confusion matrices, and `classify_all.py` writes their unknown rates separately to `unlabeled_qc/`.
- Stage 1 `git_branch` defaults to the current git branch name and is part of the output path. A new branch therefore does not reuse reference caches. Pass `--git_branch <name>` to reuse existing ones (the human script uses `knn-and-ma-et-al`; mouse references live under `census-map-fixes`).

## Commands

Run from inside the pipeline directory. Both use the `conda` profile and `-resume`. Add `-process.executor slurm` for cluster runs, and use tmux for long runs.

```bash
# Stage 1 (organism params: params.mm.json or params.hs.json)
cd predict && nextflow run main.nf -profile conda -params-file params.mm.json -resume

# Stage 2
cd score && nextflow run main.nf -profile conda -resume --predict_dir <predict outdir>/ref_500 --ref_dir <ref storeDir>/sub_500/refs \
    --cutoffs 0,0.25 --use_gap false [--qc_cutoffs 0.25]
```

Stage 2 defaults are mouse (`relabel_r`, `organism`). For human, point `--relabel_r` at `meta/census_map_human.tsv` and set `--organism homo_sapiens`.

- Human run with author-unlabeled cells (builds queries, then stage 1 only): `scripts/run_human_unlabeled_predict.sh`
- Stage 1 smoke tests (small runs): `predict/tests/run_test_mmus.sh`, `run_test_hsap.sh`, `run_test_knn.sh`
- Unit tests: `cd predict/tests && pytest test_get_census.py` (single test: `pytest test_get_census.py::<name>`)
- Stage 2 regression check against the old single pipeline: `scripts/test_score_legacy.sh`. It rebuilds a stage 1 dir with `scripts/legacy_predict_dir.py`, scores cutoffs 0 and 0.25, and diffs every table with `scripts/compare_score_runs.py`. Run it after any change to `classify_all.py` or the scoring helpers in `lib/utils.py`.

## Conventions

- Nextflow work dirs are on cosmos (`workDir` in each `nextflow.config`), and outputs go to `/cosmos/data/nextflow-eval-pipeline`. `work/`, `.nextflow*`, `logs/` and `*.h5ad` are gitignored.
- The scripts hardcode the python at `/home/rschwartz/anaconda3/envs/scanpyenv/bin/python` and write logs to `logs/` with `tee`.
