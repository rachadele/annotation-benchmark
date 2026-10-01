# Uncommitted edits from the old pipeline checkouts

Saved on 2026-10-01 before the old `nextflow_eval_pipeline` branches and worktrees were cleaned up. Both are uncommitted work that was never on any branch.

| File | Taken from | Touches |
|---|---|---|
| `main-repo-folder_was-on-ma-et-al-support.diff` | `nextflow_eval_pipeline/` (detached at `494622c`, the old `ma-et-al-support` tip) | `assets/multiqc_config.yaml`, `bin/plot_QC_combined.py`, `bin/utils.py` (marker heatmaps per subclass, class and family) |
| `main-worktree.diff` | `nextflow_eval_pipeline-worktrees/main` (on `main` at `abba99c`) | the same three files plus `conf/params.config` and `scripts/run_mmus_dataset_id_SCT_subsample.sh` |

Apply with `git apply <file>` from a checkout of the old pipeline at the matching commit.
