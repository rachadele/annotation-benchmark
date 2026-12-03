#!/usr/bin/env python
"""Old vs new F1 for human and mouse on one figure, one column per organism (cutoff 0).
Run: $CONDA_ENVS/scanpyenv/bin/python scripts/plot_f1_old_new_both.py
Reads validation/f1_old_vs_new_{human,mouse}/f1_old_vs_new.tsv (from compare_f1_old_new.py); writes validation/f1_old_vs_new_both_organisms.png."""
import os as _os, sys as _sys
_sys.path.append(_os.path.join(_os.path.dirname(_os.path.realpath(__file__)), "..", "lib"))
import repo_paths
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = str(repo_paths.REPO_ROOT / "validation")
orgs = [("Human (GSE180670, GSE211870)", "human"), ("Mouse (7 studies)", "mouse")]
mets = ["macro_f1", "weighted_f1", "micro_f1", "overall_accuracy"]
fig, axes = plt.subplots(2, 2, figsize=(11, 9.6))
notes = []
for j, (title, key) in enumerate(orgs):
    df = pd.read_csv(f"{root}/f1_old_vs_new_{key}/f1_old_vs_new.tsv", sep="\t")
    df = df[(df.cutoff.astype(float) == 0.0) & df.in_new & df.in_old]
    ax, bx = axes[0, j], axes[1, j]
    ax.plot([0, 1], [0, 1], color="gray", ls="--", lw=1)
    for m, c in [("scvi_rf", "#2563eb"), ("scvi_knn", "#16a34a"), ("seurat", "#d97706")]:
        g = df[df.method == m]
        ax.scatter(g.macro_f1_old, g.macro_f1_new, s=16, alpha=.7, c=c, label=f"{m} ({len(g)} sets)")
    ax.set_xlabel("Macro F1, old run"); ax.set_ylabel("Macro F1, new run"); ax.set_title(title, fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="upper left"); ax.set_xlim(0, 1.03); ax.set_ylim(0, 1.03)
    s = df[df.method == "seurat"]
    d = s.macro_f1_new - s.macro_f1_old
    v = df[df.method != "seurat"]
    nv = int(((v.macro_f1_new - v.macro_f1_old).abs() > 1e-9).sum())
    notes.append(f"{key}: Seurat macro F1 lower in {int((d < -1e-9).sum())}, higher in {int((d > 1e-9).sum())}, unchanged in {int((d.abs() <= 1e-9).sum())} of {len(s)} sets; scVI differs in {nv} of {len(v)}")
    w = .38
    for i, (lab, suf, col) in enumerate([("Old run", "old", "#2563eb"), ("New run (with unlabeled cells)", "new", "#d97706")]):
        vals = [s[f"{k}_{suf}"].mean() for k in mets]
        xs = [k + (i - .5) * w for k in range(4)]
        bx.bar(xs, vals, w, color=col, label=lab)
        for x, y in zip(xs, vals): bx.text(x, y + .01, f"{y:.2f}", ha="center", fontsize=8)
    bx.set_xticks(range(4)); bx.set_xticklabels(["Macro F1", "Weighted F1", "Micro F1", "Accuracy"])
    bx.set_ylim(0, 1.1); bx.set_title(f"Seurat mean over {len(s)} sets", fontsize=10); bx.legend(frameon=False, fontsize=8, loc="upper left")
cap = ("What: query-level F1 and accuracy per query x reference set (ref_500, cutoff 0), run without author-unlabeled cells (old) vs with them (new); human and mouse in separate columns.\n"
       "Read: top, dashed line = unchanged; scVI sets sit on it, Seurat sets move. Bottom, mean Seurat scores. Mouse 'new' is the older unlabeled-test run, human 'new' the predict/ + score/ run.\n"
       "Shows: " + "; ".join(notes) + ".")
fig.text(0.01, 0.005, cap, fontsize=6.5, va="bottom", ha="left", wrap=True)
fig.tight_layout(rect=(0, 0.06, 1, 1))
fig.savefig(f"{root}/f1_old_vs_new_both_organisms.png", dpi=200, facecolor="white")
print("\n".join(notes))
