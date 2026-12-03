#!/usr/bin/env python
"""Scatter of Seurat top probability per cell, 100 labeled cells only (old cell set) vs all 140 cells (new run).
Run: $CONDA_ENVS/scanpyenv/bin/python scripts/plot_seurat_extra_cells.py
Reads the output of test_seurat_extra_cells.sh; writes validation/seurat_extra_cells_test/seurat_extra_cells.png."""
import os as _os, sys as _sys
_sys.path.append(_os.path.join(_os.path.dirname(_os.path.realpath(__file__)), "..", "lib"))
import repo_paths
import glob
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = str(repo_paths.REPO_ROOT / "validation/seurat_extra_cells_test")


def top(v):
    m = pd.read_csv(glob.glob(f"{out}/{v}/*obs.relabel.tsv")[0], sep="\t", usecols=["cell_id"], dtype=str)
    p = pd.read_csv(glob.glob(f"{out}/{v}/*prediction_scores_seurat.tsv.gz")[0], sep="\t")
    return pd.Series(p.max(axis=1).to_numpy(), index=m["cell_id"])


j = pd.concat([top("labeled").rename("lab"), top("all").rename("all")], axis=1, join="inner")
d = j["all"] - j["lab"]
n_ch = int((d.abs() > 0.011).sum())
fig, ax = plt.subplots(figsize=(5.5, 5.5))
ax.plot([0, 1], [0, 1], color="gray", lw=1, ls="--")
ax.scatter(j["lab"], j["all"], s=22, c=["#d97706" if abs(x) > 0.011 else "#2563eb" for x in d], alpha=.8)
ax.set_xlabel("Top probability, 100 labeled cells only (old cell set)")
ax.set_ylabel("Top probability, all 140 cells (new run)")
ax.set_title(f"Seurat, GSE180670_1036082_GSM5467450 vs AnG\n{n_ch} of {len(j)} shared cells changed", fontsize=10)
cap = ("What: per-cell Seurat top probability for the same 100 labeled cells, scored once alone and once with 40 extra "
       "author-unlabeled cells in the query.\nRead: on the dashed line = unchanged (blue); off it = changed (orange).\n"
       f"Shows: {n_ch} of {len(j)} cells change (max {d.abs().max():.2f}, mean shift {d.mean():+.2f}); same code, params and counts.")
fig.text(0.01, 0.01, cap, fontsize=6.5, va="bottom", ha="left", wrap=True)
fig.tight_layout(rect=(0, 0.12, 1, 1))
fig.savefig(f"{out}/seurat_extra_cells.png", dpi=200, facecolor="white")
