#!/usr/bin/env python
"""Bar figure of Seurat accuracy and F1 (subclass level, cutoff 0) on the same 100 labeled cells, scored with and without 40 extra unlabeled cells.
Run: $CONDA_ENVS/scanpyenv/bin/python scripts/plot_seurat_extra_cells_f1.py
Reads the output of test_seurat_extra_cells.sh; writes validation/seurat_extra_cells_test/seurat_extra_cells_f1.{png,tsv}."""
import os as _os, sys as _sys
_sys.path.append(_os.path.join(_os.path.dirname(_os.path.realpath(__file__)), "..", "lib"))
import repo_paths
import glob
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import f1_score, accuracy_score

out = str(repo_paths.REPO_ROOT / "validation/seurat_extra_cells_test")


def load(v):
    m = pd.read_csv(glob.glob(f"{out}/{v}/*obs.relabel.tsv")[0], sep="\t", dtype=str)
    p = pd.read_csv(glob.glob(f"{out}/{v}/*scores_seurat.tsv.gz")[0], sep="\t")
    m["pred"] = p.idxmax(axis=1).to_numpy()
    return m.set_index("cell_id")


b = load("labeled")
a = load("all").loc[b.index]
rows = []
for name, d in [("Labeled cells only", b), ("With 40 extra unlabeled cells", a)]:
    rows.append(dict(run=name, accuracy=accuracy_score(d.subclass, d.pred),
                     weighted_f1=f1_score(d.subclass, d.pred, average="weighted"),
                     macro_f1=f1_score(d.subclass, d.pred, average="macro")))
df = pd.DataFrame(rows)
df.to_csv(f"{out}/seurat_extra_cells_f1.tsv", sep="\t", index=False)
fixed = int(((a.pred == a.subclass) & (b.pred != b.subclass)).sum())
broken = int(((a.pred != a.subclass) & (b.pred == b.subclass)).sum())
changed = int((a.pred != b.pred).sum())

fig, ax = plt.subplots(figsize=(6.5, 5.5))
mets = ["accuracy", "weighted_f1", "macro_f1"]
w = 0.38
for i, (c, col) in enumerate(zip(df["run"], ["#2563eb", "#d97706"])):
    vals = df.loc[i, mets].to_numpy(dtype=float)
    xs = [k + (i - .5) * w for k in range(3)]
    ax.bar(xs, vals, w, label=c, color=col)
    for x, v in zip(xs, vals):
        ax.text(x, v + .01, f"{v:.2f}", ha="center", fontsize=8)
ax.set_xticks(range(3)); ax.set_xticklabels(["Accuracy", "Weighted F1", "Macro F1"])
ax.set_ylim(0, 0.85); ax.set_ylabel("Score on the same 100 labeled cells")
ax.set_title("Seurat, GSE180670_1036082_GSM5467450 vs AnG, cutoff 0", fontsize=10)
ax.legend(frameon=False, loc="upper right", fontsize=8)
cap = ("What: Seurat subclass accuracy and F1 for the same 100 labeled cells, with and without 40 author-unlabeled cells in the query.\n"
       "Read: taller bars are better; blue and orange differ only in which cells Seurat normalized and anchored together.\n"
       f"Shows: {changed} predictions changed, {fixed} became correct and {broken} became wrong. One query and one reference only.")
fig.text(0.01, 0.01, cap, fontsize=6.5, va="bottom", ha="left")
fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig(f"{out}/seurat_extra_cells_f1.png", dpi=200, facecolor="white")
print(df.round(3).to_string(index=False))
