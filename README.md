# annotation-benchmark

This repository holds the cell-type annotation benchmark used in the manuscript. We split it into two linked Nextflow pipelines. `predict/` mapped each query to each reference and wrote per-cell label probabilities for scVI random forest, scVI kNN and Seurat. `score/` read only those probabilities, called cells below a confidence cutoff "unknown", and scored every cutoff (0 to 0.75) at each level of the cell-type hierarchy. Scoring could therefore change without repeating a prediction.

## Layout

`predict/` and `score/` hold the pipelines (`main.nf`, `modules/`, `subworkflows/`, `bin/`). `lib/` holds shared Python helpers and the path loaders. `meta/` holds the census maps (`meta/census_map_human.tsv`, `meta/census_map_mouse_author.tsv`), the cell-type hierarchy and the per-study relabel tables. `assets/` holds marker genes and gene maps. `scripts/` holds validation and helper scripts, and `validation/` holds their aggregate outputs.

## Manuscript outputs

The repository drew no manuscript figure itself. Its predictions and scores were the input to evaluation_summary.nf (Figure 2, Tables S1 to S4) and benchmark-post-hoc (Figures 3, S3 and S5 to S9). Figures S2 and S8 used the census maps in `meta/`. We ran the benchmark with

```
nextflow run predict/main.nf -params-file predict/params.hs.json   # or params.mm.json
nextflow run score/main.nf --predict_dir <predict outdir> --ref_dir <reference storeDir>/refs
```

`predict` wrote `predictions/<method>/<study>/<ref>/<query>/probs.tsv.gz` and `params.yaml` (with the git commit). `score` wrote `cutoff_<c>/<method>/<study>/<ref>/<query>/` with metrics, predicted labels and confusion matrices, plus `score_params.yaml`. For the split mouse hierarchy (Figure S9, branch `split-glutamatergic-family`, merged into `main`) we rescored the unsplit predictions with `scripts/make_split_predict_dir.py`.

## Region-matched references (mouse)

With `ref_region_split` (true in `predict/params.mm.json`, false for human) `predict` also built `<name>_region_cortex` and `<name>_region_hippocampus` references from census obs `tissue` (`lib/utils.py` `HIPPOCAMPAL_TISSUES`) for whole cortex and for each dataset reference with at least 1,000 cells in both regions; MOp stayed unsplit. Each cell type was drawn from its own seeded stream. `score/bin/assign_regions.py` assigned each query sample to cortex or hippocampus from sample metadata, with `meta/sample_region_overrides.tsv` taking precedence, and wrote `sample_region_assignment.tsv` and `unassignable_samples.tsv` beside `score_params.yaml`. `score` scored a region reference only for samples of the same region.

## Paths and software

Site paths live in `config/paths.env` (workspace, Nextflow results and work roots, conda env directory, sc-annotation-pipeline checkout). An environment variable with the same name overrides each value. Python reads them through `lib/repo_paths.py`, R through `lib/repo_paths.R` and shell through `config/load_paths.sh`. The Nextflow pipelines take the same values as params (`conda_envs`, `nf_root`, `nf_work`). Environments are in `envs/` (`r-manuscript.yml`, its lock file and `scanpyenv.yml`).

## Data

Sample metadata (per-sample disease, sex, age and similar) and per-sample tables are not included. Fetch them as described in METADATA.md at METADATA.md in the Zenodo data record (https://doi.org/10.5281/zenodo.25254640). Reference data came from CELLxGENE Census 2024-07-01.

## Related code and license

PavlidisLab/sc-annotation-pipeline (Apache-2.0, release v2.2.0) is a separate repository. This repository is released under the MIT License (`LICENSE`). Cite it with `CITATION.cff`.

## Citation
Cite the Zenodo release you used and the manuscript "Large-scale reference-guided cell type re-annotation of single-cell brain data" (Schwartz, Poirier-Morency and Pavlidis). The tables behind the figures and the sample metadata are in the Zenodo data record https://doi.org/10.5281/zenodo.25254640.
